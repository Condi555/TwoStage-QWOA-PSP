"""Stage I from arbitrary starting points: used by the two initialization studies of the paper's appendix.

Same circuit, schedule, bounds, objective and optimizer as src/stage1.py, with three differences:
  * the start (gamma, t, beta) is an argument instead of the heuristic start;
  * two mixers: "integer", sum_k (J - I)_k as in stage1.py, and "binary", sum_q X_q on the 2(N - 3) qubits;
  * both mixers are applied in closed form. The integer mixer equals the block-wise one of stage1.py up to
    floating-point rounding; the closed form is kept because the published runs were computed with it.
"""
from __future__ import annotations

import csv
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache

import numpy as np
from scipy.optimize import minimize

import problem
from stage1 import BOUNDS, OPTIONS, schedule

MIXERS = ("binary", "integer")              # the position is part of the random seed: do not reorder
PARAMETERS = ("gamma", "t", "beta")


def binary_mixer(psi, t):
    """exp(-i t sum_q X_q) = prod_q (cos t I - i sin t X_q)."""
    c, s = np.cos(t), -1j * np.sin(t)
    psi = psi.copy()
    for q in range(int(np.log2(psi.size))):
        v = psi.reshape(1 << q, 2, -1)
        a, b = v[:, 0], v[:, 1]
        old_a = a.copy()
        a *= c
        a += s * b
        b *= c
        b += s * old_a
    return psi


def integer_mixer(psi, t):
    """exp(-i t sum_k (J - I)_k), with exp(-i t (J - I)) = e^{it} [I + (e^{-4it} - 1)/4 J] on each turn."""
    phase, c = np.exp(1j * t), (np.exp(-4j * t) - 1) / 4
    n_turns = int(np.log2(psi.size)) // 2
    psi = psi.copy()
    for k in range(n_turns):
        v = psi.reshape(4 ** k, 4, -1)
        v += c * v.sum(axis=1, keepdims=True)
    return psi * phase ** n_turns


APPLY = {"binary": binary_mixer, "integer": integer_mixer}


@lru_cache(maxsize=1)
def saw_cost(length: int):
    return problem.geometry(length)[0].astype(float)               # C_SAW(x)


def state(cost, mixer: str, p1: int, theta):
    angles = schedule([float(v) for v in theta], p1)
    psi = np.full(cost.size, cost.size ** -0.5, dtype=complex)
    for gamma, t in zip(angles[0::2], angles[1::2]):
        psi = APPLY[mixer](np.exp(1j * gamma * cost) * psi, t)
    return psi


def random_starts(seed: int, length: int, mixer: str, p1: int, count: int):
    """`count` starts drawn uniformly from the optimization bounds; the seed of each setting is independent."""
    rng = np.random.default_rng(np.random.SeedSequence([seed, length, MIXERS.index(mixer), p1]))
    low, high = np.array(BOUNDS).T
    return low + rng.random((count, 3)) * (high - low)


def run_job(job: dict) -> dict:
    """One optimization. job: id, length, mixer, p1, start and any extra columns to copy to the output row."""
    job = dict(job)
    start = np.asarray(job.pop("start"), dtype=float)
    mixer, p1 = job["mixer"], job["p1"]
    cost = saw_cost(job["length"])
    feasible = cost == 0
    began = time.perf_counter()
    result = minimize(lambda theta: float(np.abs(state(cost, mixer, p1, theta)) ** 2 @ cost), start,
                      method="L-BFGS-B", bounds=BOUNDS, options=dict(OPTIONS))
    runtime = time.perf_counter() - began
    before = np.abs(state(cost, mixer, p1, start)) ** 2
    after = np.abs(state(cost, mixer, p1, result.x)) ** 2
    stop = "converged" if result.success else ("maxiter" if result.status == 1 else "optimizer_stop")
    return {**job, **{f"{k}_start": float(v) for k, v in zip(PARAMETERS, start)},
            **{f"{k}_opt": float(v) for k, v in zip(PARAMETERS, result.x)},
            "p_feasible_start": float(before[feasible].sum()), "p_feasible": float(after[feasible].sum()),
            "p_feasible_uniform": float(feasible.mean()), "expected_overlaps": float(after @ cost),
            "nit": int(result.nit), "nfev": int(result.nfev), "stop_reason": stop,
            "runtime_seconds": round(runtime, 4)}


TEXT_COLUMNS = ("id", "mixer", "stop_reason")
INT_COLUMNS = ("length", "p1", "run", "seed", "nit", "nfev")


def read_rows(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return [{k: v if k in TEXT_COLUMNS else int(v) if k in INT_COLUMNS else float(v) for k, v in r.items()}
                for r in csv.DictReader(fh)]


def write_rows(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def run_all(jobs, path, workers: int):
    """Run the jobs in parallel and write one row per run, in the order of `jobs`. Runs already in `path` are
    skipped, so an interrupted experiment is continued by repeating the same command."""
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = read_rows(path) if path.exists() else []
    seeds = {r["seed"] for r in rows if "seed" in r} | {j["seed"] for j in jobs if "seed" in j}
    if len(seeds) > 1:
        raise SystemExit(f"{path} holds runs of another seed ({sorted(seeds)}); use another --output")
    done = {r["id"] for r in rows}
    todo = [j for j in jobs if j["id"] not in done]
    print(f"{len(todo)} runs to do, {len(done)} already in {path}", flush=True)
    if not todo:
        return
    position = {j["id"]: i for i, j in enumerate(jobs)}
    todo.sort(key=lambda j: -(4 ** j["length"]) * j["p1"])          # largest runs first
    began = last = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run_job, j) for j in todo]
        for i, f in enumerate(as_completed(futures), 1):
            rows.append(f.result())
            if time.perf_counter() - last > 10 or i == len(todo):
                rows.sort(key=lambda r: position.get(r["id"], len(position)))
                write_rows(rows, path)
                last = time.perf_counter()
                print(f"  [{i}/{len(todo)}] {last - began:.0f}s", flush=True)
    print(f"done -> {path}", flush=True)
