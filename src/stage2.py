"""Stage II: optimize Q_II for one sequence with a quantum walk of depth p2 (exact state vectors).

Circuit: |psi> = prod_l exp(-i t_l H_M) exp(-i gamma_l Q_II) |psi_0>, parameters (gamma_1, t_1, ..., gamma_p2, t_p2).
Four methods = initial state x mixer:
  uniform_integer       |s> (uniform)    H_int = sum_k (J - I)_k      ("Standard QWOA")
  anchor_integer        |r> (anchor)     H_int
  uniform_anchor_mixer  |s>              H_r = |r><r|, exp(-i t H_r) = I + (e^{-it} - 1)|r><r|
  anchor_qwoa           |r>              H_r                          ("AQWOA", the full two-stage framework)
Objective CVaR_alpha(Q_II) with alpha = 0.25: the mean of Q_II over the lowest-cost 25% of the probability mass.
L-BFGS-B with the exact (adjoint) gradient, gamma_l in [-2 pi, 2 pi], t_l in [0, pi], maxiter 500,
ftol 1e-10, gtol 1e-7.
"""
from __future__ import annotations

import json
import time

import numpy as np
from scipy.optimize import minimize

import problem

METHODS = {"uniform_integer": ("uniform", "integer"), "anchor_integer": ("anchor", "integer"),
           "uniform_anchor_mixer": ("uniform", "anchor"), "anchor_qwoa": ("anchor", "anchor")}
LABELS = {"uniform_integer": "Standard QWOA", "anchor_integer": "Anchor + Integer mixer",
          "uniform_anchor_mixer": "Uniform + Anchor mixer", "anchor_qwoa": "AQWOA"}
SETTINGS = {"alpha": 0.25, "gamma_bounds": [-2 * np.pi, 2 * np.pi], "time_bounds": [0.0, np.pi],
            "maxiter": 500, "ftol": 1e-10, "gtol": 1e-7}
TURNS_PER_BLOCK = 2                         # the integer mixer acts on blocks of up to 2 turns (16 x 16 unitaries)


# ---------------------------------------------------------------- mixers
class IntegerMixer:
    """exp(-i t H_int) with H_int = sum_k (J - I)_k, applied block by block."""

    def __init__(self, n_turns: int):
        local = np.ones((4, 4)) - np.eye(4)
        self.blocks = []
        s = 0
        while s < n_turns:
            m = min(TURNS_PER_BLOCK, n_turns - s)
            gen = sum(np.kron(np.kron(np.eye(4 ** k), local), np.eye(4 ** (m - k - 1))) for k in range(m))
            w, v = np.linalg.eigh(gen)
            self.blocks.append((4 ** s, 4 ** m, 4 ** (n_turns - s - m), gen.astype(complex), w, v))
            s += m

    @staticmethod
    def _act(psi, mat, left, dim, right):
        if right == 1:
            return (psi.reshape(left, dim) @ mat.T).reshape(-1)
        return np.matmul(mat, psi.reshape(left, dim, right)).reshape(-1)

    def apply(self, psi, t):
        for left, dim, right, _, w, v in self.blocks:
            psi = self._act(psi, (v * np.exp(-1j * t * w)) @ v.T, left, dim, right)
        return psi

    def generator(self, psi):
        """H_int psi (used by the adjoint gradient)."""
        out = np.zeros_like(psi)
        for left, dim, right, gen, _, _ in self.blocks:
            out += self._act(psi, gen, left, dim, right)
        return out


class AnchorMixer:
    """exp(-i t |r><r|) = I + (e^{-it} - 1)|r><r|."""

    def __init__(self, r):
        self.r = r

    def apply(self, psi, t):
        return psi + np.expm1(-1j * t) * self.r * np.vdot(self.r, psi)

    def generator(self, psi):
        return self.r * np.vdot(self.r, psi)


# ---------------------------------------------------------------- model of one sequence
class Model:
    def __init__(self, sequence, length, lam, anchor, overlaps, contact):
        interaction = problem.interaction_energy(sequence, contact)            # E_int(x)
        self.feasible = overlaps == 0
        e0 = float(interaction[self.feasible].min())
        self.x_star = self.feasible & np.isclose(interaction, e0, rtol=0, atol=1e-10)
        self.cost = interaction + lam * overlaps                               # Q_II(x)
        ground = np.isclose(self.cost, self.cost.min(), rtol=0, atol=1e-9)
        self.ground_is_x_star = bool(np.array_equal(ground, self.x_star))
        self.levels, self.level_index = np.unique(self.cost, return_inverse=True)
        self.order = np.argsort(self.cost, kind="stable")
        self.sorted_cost = self.cost[self.order]
        self.anchor = anchor
        self.mixers = {"integer": IntegerMixer(length - 3), "anchor": AnchorMixer(anchor)}

    def phase(self, gamma):
        """Diagonal of exp(-i gamma Q_II)."""
        return np.exp(-1j * gamma * self.levels)[self.level_index]

    def initial(self, kind):
        if kind == "anchor":
            return self.anchor.astype(complex).copy()
        d = self.cost.size
        return np.full(d, d ** -0.5, dtype=complex)

    def run(self, theta, init, mixer):
        mix = self.mixers[mixer]
        psi = self.initial(init)
        for gamma, t in np.asarray(theta).reshape(-1, 2):
            psi = mix.apply(self.phase(gamma) * psi, t)
        return psi

    def _boundary(self, probs, alpha):
        """CVaR_alpha and the cost c_k at which the lowest alpha of the probability mass ends."""
        p = probs[self.order]
        cum = np.cumsum(p)
        k = min(int(np.searchsorted(cum, alpha)), len(p) - 1)
        before = cum[k - 1] if k > 0 else 0.0
        value = (np.dot(p[:k], self.sorted_cost[:k]) + (alpha - before) * self.sorted_cost[k]) / alpha
        return float(value), float(self.sorted_cost[k])

    def cvar(self, probs, alpha):
        return self._boundary(probs, alpha)[0]

    def value_and_grad(self, theta, init, mixer, alpha):
        """CVaR and its exact gradient: dCVaR/dp_x = min(c_x - c_k, 0)/alpha, back-propagated through the layers."""
        theta = np.asarray(theta, dtype=float)
        mix = self.mixers[mixer]
        psi = self.run(theta, init, mixer)
        value, ck = self._boundary(np.abs(psi) ** 2, alpha)
        lam = (np.minimum(self.cost - ck, 0.0) / alpha) * psi
        grad = np.empty_like(theta)
        for layer in reversed(range(theta.size // 2)):
            gamma, t = theta[2 * layer], theta[2 * layer + 1]
            grad[2 * layer + 1] = 2.0 * np.vdot(lam, mix.generator(psi)).imag
            lam, psi = mix.apply(lam, -t), mix.apply(psi, -t)
            grad[2 * layer] = 2.0 * np.vdot(lam, self.cost * psi).imag
            back = np.conj(self.phase(gamma))
            lam, psi = back * lam, back * psi
        return value, grad

    def metrics(self, psi):
        probs = np.abs(psi) ** 2
        return {"p_feasible": float(probs[self.feasible].sum()), "p_gs": float(probs[self.x_star].sum()),
                "norm": float(probs.sum())}


# ---------------------------------------------------------------- one optimization run
_GEOMETRY = {}


def _geometry(length):
    if length not in _GEOMETRY:
        _GEOMETRY.clear()
        _GEOMETRY[length] = problem.geometry(length)
    return _GEOMETRY[length]


def run_job(job: dict) -> dict:
    """job: id, length, instance, sequence, method, lambda, p1, p2, start, anchor_file."""
    overlaps, contact = _geometry(job["length"])
    anchor = np.load(job["anchor_file"])["anchor"]
    model = Model(job["sequence"], job["length"], job["lambda"], anchor, overlaps, contact)
    init, mixer = METHODS[job["method"]]
    s = SETTINGS
    bounds = [tuple(s["gamma_bounds"]), tuple(s["time_bounds"])] * job["p2"]
    counter = {"fe": 0}

    def fun(theta):
        counter["fe"] += 1
        return model.value_and_grad(theta, init, mixer, s["alpha"])

    began = time.perf_counter()
    res = minimize(fun, np.asarray(job["start"], dtype=float), jac=True, method="L-BFGS-B", bounds=bounds,
                   options={"maxiter": s["maxiter"], "ftol": s["ftol"], "gtol": s["gtol"]})
    psi = model.run(res.x, init, mixer)
    met, met0 = model.metrics(psi), model.metrics(model.initial(init))
    stop = "converged" if res.success else ("maxiter" if res.nit >= s["maxiter"] else "optimizer_stop")
    return {"p1": job["p1"], "p2": job["p2"], "id": job["id"], "length": job["length"],
            "instance": job["instance"], "sequence": job["sequence"], "arm": job["method"],
            "lambda": job["lambda"], "ground_is_x_star": model.ground_is_x_star,
            "x_star_size": int(model.x_star.sum()), "p_feasible": met["p_feasible"], "p_gs": met["p_gs"],
            "norm_error": abs(met["norm"] - 1.0), "p_feasible_init": met0["p_feasible"],
            "p_gs_init": met0["p_gs"], "objective": float(res.fun), "nit": int(res.nit), "nfev": counter["fe"],
            "stop_reason": stop, "runtime_seconds": round(time.perf_counter() - began, 2),
            "theta_star": json.dumps(res.x.tolist())}
