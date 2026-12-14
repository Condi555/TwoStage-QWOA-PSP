"""Stage I: prepare the anchor state |r> with NVQWOA on the SAW cost Q_I (exact state vectors).

Circuit (p1 layers, starting from the uniform superposition |s>)
  |r> = prod_l exp(-i t_l H_int) exp(+i gamma_l Q_I) |s>
  H_int = sum_k (J - I)_k: integer mixer, complete graph K4 on the four labels of each turn k.
Linear schedule with three parameters (gamma, t, beta), u_l = (l - 1)/(p1 - 1):
  gamma_l = gamma (beta + (1 - beta) u_l),   t_l = t (1 - (1 - beta) u_l)
Heuristic initialization (gamma, t, beta) = (1/sqrt(p1), 1/sqrt(p1), 0.15); bounds gamma in [0, 2 pi],
t in [0, pi], beta in [0, 1]. Objective <Q_I>, minimized with L-BFGS-B and SciPy's finite-difference gradient
(maxiter 500, ftol 1e-9, gtol 1e-6). Stage I depends on N only, so one anchor state serves every sequence.
"""
from __future__ import annotations

import time

import numpy as np
from scipy.optimize import minimize

import problem

HEURISTIC_START = (1.0, 1.0, 0.15)          # (a, b, beta) -> start (a / sqrt(p1), b / sqrt(p1), beta)
BOUNDS = ((0.0, 2 * np.pi), (0.0, np.pi), (0.0, 1.0))
OPTIONS = {"maxiter": 500, "maxfun": 10 ** 9, "ftol": 1e-9, "gtol": 1e-6}
TURNS_PER_BLOCK = 3                         # the mixer acts on blocks of up to 3 turns (64 x 64 unitaries)


def schedule(theta, p1: int) -> np.ndarray:
    """(gamma, t, beta) -> per-layer angles [gamma_1, t_1, ..., gamma_p1, t_p1]."""
    gamma, t, beta = theta
    u = np.linspace(0.0, 1.0, p1)
    angles = np.empty(2 * p1)
    angles[0::2] = gamma * (beta + (1 - beta) * u)
    angles[1::2] = t * (1 - (1 - beta) * u)
    return angles


def _turn_generator() -> np.ndarray:
    """J - I on one turn, written in the two-qubit label basis 2 q_odd + q_even: X(x)I + I(x)X + X(x)X."""
    x, eye = np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(2)
    generator = np.kron(x, eye) + np.kron(eye, x)
    return generator + np.kron(x, x)


def _sum_over_sites(local: np.ndarray, sites: int) -> np.ndarray:
    d = local.shape[0]
    total = np.zeros((d ** sites, d ** sites))
    for s in range(sites):
        total += np.kron(np.kron(np.eye(d ** s), local), np.eye(d ** (sites - s - 1)))
    return total


def _apply_axis(psi, matrix, shape, axis):
    left, dim, right = int(np.prod(shape[:axis])), shape[axis], int(np.prod(shape[axis + 1:]))
    if right == 1:
        return (psi.reshape(left, dim) @ matrix.T).reshape(-1)
    if left == 1:
        return (matrix @ psi.reshape(dim, right)).reshape(-1)
    return np.matmul(matrix, psi.reshape(left, dim, right)).reshape(-1)


class IntegerMixer:
    """exp(-i t H_int), applied block by block (each block = up to 3 consecutive turns)."""

    def __init__(self, n_turns: int):
        groups = [min(TURNS_PER_BLOCK, n_turns - k) for k in range(0, n_turns, TURNS_PER_BLOCK)]
        self.shape = tuple(4 ** m for m in groups)
        local = _turn_generator()
        self.blocks = []
        for axis, sites in enumerate(groups):
            w, v = np.linalg.eigh(_sum_over_sites(local, sites))
            self.blocks.append((axis, w, v))

    def apply(self, psi, t):
        for axis, w, v in self.blocks:
            psi = _apply_axis(psi, (v * np.exp(-1j * t * w)) @ v.T, self.shape, axis)
        return psi


class NVQWOA:
    """Exact state-vector NVQWOA for Q_I = C_SAW on the turn register of a chain of `length` residues."""

    def __init__(self, length: int, p1: int, overlaps=None):
        if overlaps is None:
            overlaps = problem.geometry(length)[0]
        self.length, self.p1 = length, p1
        self.cost = np.asarray(overlaps).astype(float)                 # C_SAW(x)
        self.levels, self.level_index = np.unique(-self.cost, return_inverse=True)
        self.mixer = IntegerMixer(length - 3)
        dim = self.cost.size
        self.uniform = np.full(dim, 1 / np.sqrt(dim), dtype=complex)

    def state(self, angles) -> np.ndarray:
        """Apply exp(-i t_l H_int) exp(+i gamma_l Q_I) for l = 1..p1 to the uniform superposition."""
        psi = np.array(self.uniform, dtype=complex)
        for layer in range(self.p1):
            psi = np.exp(-1j * angles[2 * layer] * self.levels)[self.level_index] * psi
            psi = self.mixer.apply(psi, angles[2 * layer + 1])
        return psi

    def expected_overlaps(self, theta) -> float:
        probabilities = np.abs(self.state(schedule(theta, self.p1))) ** 2
        return float(probabilities @ self.cost)


def run_stage1(length: int, p1: int = 20, overlaps=None) -> dict:
    """Optimize (gamma, t, beta) from the heuristic start; return the record and the anchor state |r>."""
    model = NVQWOA(length, p1, overlaps)
    a, b, beta0 = HEURISTIC_START
    start = np.array([a / np.sqrt(p1), b / np.sqrt(p1), beta0])
    began = time.perf_counter()
    result = minimize(model.expected_overlaps, start, method="L-BFGS-B", bounds=np.array(BOUNDS, dtype=float),
                      options=dict(OPTIONS))
    runtime = time.perf_counter() - began
    stop = "converged" if result.success else ("maxiter" if result.status == 1 else "optimizer_stop")
    angles = schedule(result.x, p1)
    state = model.state(angles)
    probabilities = np.abs(state) ** 2
    feasible = model.cost == 0
    return {"length": length, "p1": p1, "start": start.tolist(), "theta": result.x.tolist(),
            "p_feasible": float(probabilities[feasible].sum()),
            "expected_overlaps": float(probabilities @ model.cost),
            "uniform_p_feasible": float(feasible.mean()),
            "nit": int(result.nit), "nfev": int(result.nfev), "stop_reason": stop,
            "runtime_seconds": round(runtime, 3),
            "layer_gammas": angles[0::2].tolist(), "layer_times": angles[1::2].tolist(), "state": state}
