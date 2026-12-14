"""Problem definition: tetrahedral lattice, turn encoding, cost functions and problem instances.

Encoding
  A chain of N residues has N - 1 bonds. The first two turns are fixed to the labels (0, 1); the remaining
  N - 3 turns form the turn string x, each turn stored in two qubits (label = 2 q_odd + q_even), big endian
  (the first free turn is the most significant pair). The register has n_t = 2(N - 3) qubits and 4^(N-3)
  basis states.

Geometry (four-axis representation of the tetrahedral lattice)
  Bond k has displacement (-1)^k e_{a_k} in Z^4, where a_k is its label; bead positions are cumulative sums.
  d(i, j) = |r_i - r_j|^2; d = 0 means two residues share a site, d = 1 means they are lattice neighbours.

Cost functions (both diagonal in the computational basis)
  C_SAW(x)  = number of residue pairs with d(i, j) = 0 (backtracking included)        -> Q_I
  E_int(x)  = sum over contact pairs (i, j) of eps_{s_i s_j} [d(i, j) = 1]           -> Q_int
  Q_II(x)   = E_int(x) + lambda_N C_SAW(x)
  Contact pairs: j >= i + 5 and j - i odd. eps is the Miyazawa-Jernigan energy (mj_matrix.txt), all < 0.
  lambda_N = floor(|eps_min| max_{x infeasible} n_c(x) / C_SAW(x)) + 1, which makes Q_II > 0 on every
  infeasible x, so the ground states of Q_II are exactly the minimum-energy self-avoiding conformations X*.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
FIXED_TURNS = (0, 1)
MJ_ORDER = "CMFILVWYAGTSNQDEHRKP"
MJ_FILE = Path(__file__).absolute().parent / "mj_matrix.txt"


# ---------------------------------------------------------------- Miyazawa-Jernigan energies
@lru_cache(maxsize=1)
def mj_matrix() -> np.ndarray:
    """Symmetric 20 x 20 MJ contact energies, residue order MJ_ORDER (the file stores the upper triangle)."""
    header = "".join(MJ_FILE.read_text(encoding="utf-8").splitlines()[0].split())
    if header != MJ_ORDER:
        raise ValueError(f"unexpected MJ residue order in {MJ_FILE}: {header!r}")
    upper = np.loadtxt(MJ_FILE, skiprows=1, dtype=float)
    if upper.shape != (20, 20):
        raise ValueError(f"expected a 20x20 MJ table, got {upper.shape}")
    matrix = upper + upper.T - np.diag(np.diag(upper))
    matrix.setflags(write=False)
    return matrix


def mj_energy(a: str, b: str) -> float:
    return float(mj_matrix()[MJ_ORDER.index(a), MJ_ORDER.index(b)])


# ---------------------------------------------------------------- lattice
def n_turn_qubits(length: int) -> int:
    return 2 * (length - 3)


def contact_pairs(length: int) -> tuple:
    """Residue pairs (i, j), 0-based, that can form a non-bonded contact: j >= i + 5 and j - i odd."""
    return tuple((i, j) for i in range(length) for j in range(i + 5, length, 2))


def geometry(length: int):
    """overlaps[x] = C_SAW(x) and contact[x, a] = [d = 1 for contact_pairs(length)[a]] for every turn string x."""
    fixed = FIXED_TURNS
    free = length - 1 - len(fixed)
    dim = 4 ** free
    index = np.arange(dim)
    codes = np.zeros((dim, length - 1), dtype=np.int8)
    codes[:, :len(fixed)] = fixed
    for k in range(free):
        codes[:, len(fixed) + k] = (index >> (2 * (free - 1 - k))) & 3
    sign = (1 - 2 * (np.arange(length - 1) % 2)).astype(np.int16)
    steps = np.eye(4, dtype=np.int16)[codes] * sign[None, :, None]
    axes = np.concatenate((np.zeros((dim, 1, 4), np.int16), steps.cumsum(axis=1, dtype=np.int16)), axis=1)

    def dist(i, j):
        d = axes[:, i] - axes[:, j]
        return (d * d).sum(axis=1)

    overlaps = np.zeros(dim, np.int32)
    for i in range(length):
        for j in range(i + 1, length):
            overlaps += dist(i, j) == 0
    pairs = contact_pairs(length)
    contact = np.zeros((dim, len(pairs)), bool)
    for a, (i, j) in enumerate(pairs):
        contact[:, a] = dist(i, j) == 1
    return overlaps, contact


def penalty_weight(overlaps, contact) -> float:
    """lambda_N = floor(|eps_min| max_{x infeasible} n_c(x) / C_SAW(x)) + 1 (depends on N only)."""
    infeasible = overlaps > 0
    ratio = float((contact.sum(axis=1)[infeasible] / overlaps[infeasible]).max())
    return float(np.floor(-mj_matrix().min() * ratio) + 1.0)


def interaction_energy(sequence: str, contact) -> np.ndarray:
    """E_int(x) for every turn string x: MJ energy summed over the contact pairs that are lattice neighbours."""
    pairs = contact_pairs(len(sequence))
    epsilon = np.array([mj_energy(sequence[i], sequence[j]) for i, j in pairs])
    return contact @ epsilon


# ---------------------------------------------------------------- problem instances
def derived_seed(seed: int, *labels: int) -> int:
    """Reproducible integer seed for one task, derived from the master seed and integer labels."""
    return int(np.random.SeedSequence([seed, *labels]).generate_state(1)[0])


def instances(seed: int, length: int, count: int, p2: int) -> list:
    """`count` distinct random sequences of one length, each with a random Stage-II start of depth p2.

    Sequence residues are drawn uniformly from the 20 amino acids (seed derived_seed(seed, 11, N)); the start is
    gamma_l ~ U(-pi, pi), t_l ~ U(0, pi) for every layer (seed derived_seed(seed, 41, N, instance, p2)), stored
    as [gamma_1, t_1, ..., gamma_p2, t_p2]. Every Stage-II method uses the same start for a given sequence and p2.
    """
    rng = np.random.default_rng(derived_seed(seed, 11, length))
    sequences = []
    while len(sequences) < count:
        sequence = "".join(rng.choice(list(AMINO_ACIDS), length))
        if sequence not in sequences:
            sequences.append(sequence)
    plans = []
    for instance, sequence in enumerate(sequences):
        start_rng = np.random.default_rng(derived_seed(seed, 41, length, instance, p2))
        gamma = start_rng.uniform(-np.pi, np.pi, p2)
        time = start_rng.uniform(0.0, np.pi, p2)
        plans.append({"id": f"N{length}_{instance:02d}", "length": length, "instance": instance,
                      "sequence": sequence, "start": np.column_stack((gamma, time)).ravel().tolist()})
    return plans
