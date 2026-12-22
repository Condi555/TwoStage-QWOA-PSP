"""Consistency checks of the simulation code against independent references (runs in a few seconds).

  1. geometry: overlaps and contacts agree with an independent enumeration in 3D tetrahedral coordinates,
     and the number of self-avoiding conformations |F| is 27, 79, 233, 683 for N = 6..9;
  2. penalty weight lambda_N = 4, 15, 23, 30 for N = 6..9, and the ground states of Q_II are X*;
  3. all integer-mixer implementations, the binary mixer, the anchor mixer and the Stage-I circuit agree with
     dense expm;
  4. CVaR agrees with a direct formula, and the adjoint gradient agrees with central finite differences
     for all four Stage-II methods.

    python src/self_test.py
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm

import problem
import stage1
import stage1_starts
import stage2

TETRA_STEPS = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
FEASIBLE_COUNT = {6: 27, 7: 79, 8: 233, 9: 683}
LAMBDA = {6: 4.0, 7: 15.0, 8: 23.0, 9: 30.0}


def _geometry_3d(length):
    """Overlaps and contacts from bead positions in 3D (neighbours are at squared distance 3)."""
    free = length - 3
    dim = 4 ** free
    index = np.arange(dim)
    codes = np.zeros((dim, length - 1), dtype=int)
    codes[:, :2] = problem.FIXED_TURNS
    for k in range(free):
        codes[:, 2 + k] = (index >> (2 * (free - 1 - k))) & 3
    sign = 1 - 2 * (np.arange(length - 1) % 2)
    pos = np.concatenate((np.zeros((dim, 1, 3), int), (TETRA_STEPS[codes] * sign[None, :, None]).cumsum(axis=1)),
                         axis=1)
    d2 = lambda i, j: ((pos[:, i] - pos[:, j]) ** 2).sum(axis=1)  # noqa: E731
    overlaps = sum((d2(i, j) == 0).astype(int) for i in range(length) for j in range(i + 1, length))
    contact = np.column_stack([d2(i, j) == 3 for i, j in problem.contact_pairs(length)])
    return overlaps, contact


def _dense_integer_generator(n_turns):
    local = np.ones((4, 4)) - np.eye(4)
    return sum(np.kron(np.kron(np.eye(4 ** k), local), np.eye(4 ** (n_turns - k - 1))) for k in range(n_turns))


def _random_state(rng, dim):
    psi = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    return psi / np.linalg.norm(psi)


def run():
    rng = np.random.default_rng(3)

    # 1-2. geometry, |F|, lambda_N, ground states
    for n in (6, 7, 8, 9):
        overlaps, contact = problem.geometry(n)
        ref_overlaps, ref_contact = _geometry_3d(n)
        assert np.array_equal(overlaps, ref_overlaps) and np.array_equal(contact, ref_contact), n
        assert int((overlaps == 0).sum()) == FEASIBLE_COUNT[n], n
        lam = problem.penalty_weight(overlaps, contact)
        assert lam == LAMBDA[n], (n, lam)
        sequence = "".join(rng.choice(list(problem.AMINO_ACIDS), n))
        model = stage2.Model(sequence, n, lam, _random_state(rng, 4 ** (n - 3)), overlaps, contact)
        assert model.ground_is_x_star, (n, sequence)

    # 3. mixers and the Stage-I circuit against dense matrices
    t = 0.731
    for n_turns in (4, 5):
        h_int = _dense_integer_generator(n_turns)
        psi = _random_state(rng, 4 ** n_turns)
        exact = expm(-1j * t * h_int) @ psi
        assert np.allclose(stage1.IntegerMixer(n_turns).apply(psi, t), exact)
        mixer = stage2.IntegerMixer(n_turns)
        assert np.allclose(mixer.apply(psi, t), exact)
        assert np.allclose(mixer.generator(psi), h_int @ psi)
        assert np.allclose(stage1_starts.integer_mixer(psi, t), exact)
        x, qubits = np.array([[0, 1], [1, 0]]), 2 * n_turns
        h_bin = sum(np.kron(np.kron(np.eye(2 ** q), x), np.eye(2 ** (qubits - q - 1))) for q in range(qubits))
        assert np.allclose(stage1_starts.binary_mixer(psi, t), expm(-1j * t * h_bin) @ psi)
        r = _random_state(rng, 4 ** n_turns)
        assert np.allclose(stage2.AnchorMixer(r).apply(psi, t), expm(-1j * t * np.outer(r, r.conj())) @ psi)

    length, p1 = 7, 4
    nv = stage1.NVQWOA(length, p1)
    angles = stage1.schedule((0.7, 0.4, 0.3), p1)
    h_int = _dense_integer_generator(length - 3)
    psi = np.full(nv.cost.size, nv.cost.size ** -0.5, dtype=complex)
    for gamma, tau in zip(angles[0::2], angles[1::2]):
        psi = expm(-1j * tau * h_int) @ (np.exp(1j * gamma * nv.cost) * psi)
    assert np.allclose(nv.state(angles), psi, atol=1e-12)
    assert np.allclose(stage1_starts.state(nv.cost, "integer", p1, (0.7, 0.4, 0.3)), psi, atol=1e-12)

    # 4. CVaR and the adjoint gradient
    overlaps, contact = problem.geometry(length)
    lam = problem.penalty_weight(overlaps, contact)
    model = stage2.Model("AKLMDEW", length, lam, _random_state(rng, 4 ** (length - 3)), overlaps, contact)
    alpha, p2 = 0.25, 4
    theta = np.column_stack((rng.uniform(-np.pi, np.pi, p2), rng.uniform(0, np.pi, p2))).ravel()
    for method, (init, mixer) in stage2.METHODS.items():
        probs = np.abs(model.run(theta, init, mixer)) ** 2
        order = np.argsort(model.cost, kind="stable")
        mass, before = probs[order], np.r_[0.0, np.cumsum(probs[order])[:-1]]
        direct = np.dot(np.minimum(mass, np.maximum(alpha - before, 0.0)), model.cost[order]) / alpha
        value, grad = model.value_and_grad(theta, init, mixer, alpha)
        assert np.isclose(value, direct), method
        h, fd = 1e-6, np.empty_like(theta)
        for i in range(theta.size):
            e = np.zeros_like(theta)
            e[i] = h
            fd[i] = (model.cvar(np.abs(model.run(theta + e, init, mixer)) ** 2, alpha)
                     - model.cvar(np.abs(model.run(theta - e, init, mixer)) ** 2, alpha)) / (2 * h)
        err = np.abs(grad - fd).max() / max(1.0, np.abs(fd).max())
        assert err < 1e-5, (method, err)
    print("self-test passed (geometry, |F|, lambda_N, mixers, Stage-I circuit, CVaR, adjoint gradient)", flush=True)


if __name__ == "__main__":
    run()
