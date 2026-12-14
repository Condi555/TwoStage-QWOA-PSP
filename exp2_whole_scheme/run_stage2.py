#!/usr/bin/env python3
"""Stage II of the two-stage framework: the four methods on N = 6..11, 50 sequences per length, p2 = 5, 10, 20, 30.

Every run optimizes CVaR_0.25(Q_II) for one (sequence, p2, method) from the shared random start of that
sequence and p2 (src/problem.py: instances), using the anchor states prepared by
exp1_saw_preparation/prepare_anchors.py. The full experiment is 6 x 50 x 4 x 4 = 4800 runs; with 12 processes
it takes about 5-6 hours. Results go to <output>/results.csv, one row per run, rewritten every 30 finished runs.
The script resumes: runs whose id is already in results.csv are skipped, so an interrupted experiment is
continued by repeating the same command.

    python exp2_whole_scheme/run_stage2.py --lengths 6 7 --count 2 --depths 5 20 --output smoke   # ~1 min test
    python exp2_whole_scheme/run_stage2.py --output rerun                                           # full run
    python exp2_whole_scheme/run_stage2.py --summary --output rerun                                 # summary
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402

HERE = Path(__file__).absolute().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
import problem  # noqa: E402
import self_test  # noqa: E402
import stage2  # noqa: E402

DEFAULTS = {"lengths": [6, 7, 8, 9, 10, 11], "sequences": 50, "depths": [5, 10, 20, 30],
            "methods": list(stage2.METHODS), "seed": 20261107}


def write_rows(rows, path):
    order = list(stage2.METHODS)
    rows.sort(key=lambda r: (int(r["p2"]), int(r["length"]), int(r["instance"]), order.index(r["arm"])))
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def summary(path):
    import pandas as pd
    d = pd.read_csv(path)
    print(f"rows {len(d)} | ground states of Q_II = X* everywhere: {d.ground_is_x_star.all()} | "
          f"max norm error {d.norm_error.max():.1e} | stop {d.stop_reason.value_counts().to_dict()}")
    methods = [m for m in stage2.METHODS if m in set(d.arm)]
    for col, name in (("p_gs", "P_GS"), ("p_feasible", "P_F")):
        t = 100 * d.pivot_table(index=["p2", "arm"], columns="length", values=col, aggfunc="mean")
        t = t.reindex([(p, a) for p in sorted(d.p2.unique()) for a in methods if (p, a) in t.index])
        print(f"\nmean {name} (%)\n{t.round(2)}")


def relative(path):
    try:
        return Path(os.path.relpath(path, ROOT)).as_posix()
    except ValueError:                                   # another drive on Windows
        return str(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lengths", type=int, nargs="+", default=DEFAULTS["lengths"])
    ap.add_argument("--count", type=int, default=DEFAULTS["sequences"], help="sequences per length")
    ap.add_argument("--depths", type=int, nargs="+", default=DEFAULTS["depths"], help="Stage-II depths p2")
    ap.add_argument("--methods", nargs="+", choices=list(stage2.METHODS), default=DEFAULTS["methods"])
    ap.add_argument("--seed", type=int, default=DEFAULTS["seed"],
                    help="master seed of the sequences and random starts (default 20261107)")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--anchors", type=Path, default=ROOT / "exp1_saw_preparation" / "anchors",
                    help="folder with anchor_N*.npz and stage1_anchors.json from prepare_anchors.py")
    ap.add_argument("--output", type=Path, default=HERE / "results")
    ap.add_argument("--summary", action="store_true", help="only print a summary of <output>/results.csv")
    args = ap.parse_args()
    out, results = args.output, args.output / "results.csv"
    if args.summary:
        summary(results)
        return

    config_path = out / "run_config.json"
    if results.exists() and config_path.exists():           # resuming: never mix runs of two master seeds
        old_seed = json.loads(config_path.read_text(encoding="utf-8"))["settings"]["seed"]
        if old_seed != args.seed:
            raise SystemExit(f"{out} holds results for seed {old_seed}, not {args.seed}; use another --output")
    self_test.run()
    out.mkdir(parents=True, exist_ok=True)

    stage1 = {r["length"]: r for r in json.loads((args.anchors / "stage1_anchors.json").read_text(encoding="utf-8"))}
    lambdas, anchor_pf = {}, {}
    for n in args.lengths:
        overlaps, contact = problem.geometry(n)
        lambdas[n] = problem.penalty_weight(overlaps, contact)
        anchor = np.load(args.anchors / f"anchor_N{n}.npz")["anchor"]
        anchor_pf[n] = float((np.abs(anchor) ** 2)[overlaps == 0].sum())
        print(f"N={n}: lambda_N={lambdas[n]:g}, anchor P_F={anchor_pf[n]:.5f} (p1={stage1[n]['p1']})", flush=True)
    import scipy
    config = {"settings": {"lengths": args.lengths, "sequences": args.count, "depths": args.depths,
                           "methods": args.methods, "seed": args.seed, **stage2.SETTINGS},
              "lambda_N": lambdas, "anchor_p_feasible": anchor_pf, "anchors": relative(args.anchors),
              "environment": {"python": platform.python_version(), "numpy": np.__version__,
                              "scipy": scipy.__version__, "platform": platform.platform()}}
    config_path.write_text(json.dumps(config, indent=1), encoding="utf-8")

    rows = []
    if results.exists():
        with results.open() as fh:
            rows = list(csv.DictReader(fh))
    done = {r["id"] for r in rows}
    jobs = []
    for n in args.lengths:
        for p2 in args.depths:
            for plan in problem.instances(args.seed, n, args.count, p2):
                for method in args.methods:
                    jid = f"{plan['id']}_{method}_p2{p2}"
                    if jid not in done:
                        jobs.append(dict(plan, id=jid, method=method, p1=stage1[n]["p1"], p2=p2,
                                         **{"lambda": lambdas[n]},
                                         anchor_file=str(args.anchors / f"anchor_N{n}.npz")))
    jobs.sort(key=lambda j: (j["method"] != "anchor_qwoa", -j["length"], -j["p2"]))   # slowest first
    print(f"{len(jobs)} runs to do, {len(done)} already in {results}", flush=True)

    began = time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(stage2.run_job, j) for j in jobs]
        for i, f in enumerate(as_completed(futures), 1):
            rows.append(f.result())
            if i % 30 == 0 or i == len(jobs):
                print(f"  [{i}/{len(jobs)}] {time.perf_counter() - began:.0f}s", flush=True)
                write_rows(rows, results)
    print(f"done in {time.perf_counter() - began:.0f}s -> {results}", flush=True)
    if rows:
        summary(results)


if __name__ == "__main__":
    main()
