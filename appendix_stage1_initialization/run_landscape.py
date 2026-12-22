#!/usr/bin/env python3
"""Appendix study 2 (paper figure fig:anchor_landscape): where good Stage-I starting points lie.

Two sets of runs on N = 6, 7, 8 with both the binary and the integer mixer:
  random  30 random starts for each of 12 depths p1 = 2..30 (2160 runs), drawn uniformly from gamma in [0, 2 pi],
          t in [0, pi], beta in [0, 1]                                         -> landscape_random.csv, panels a, b
  grid    18 x 18 logarithmic grid of scaled starts a = gamma sqrt(p1) in [0.1, 8], b = t sqrt(p1) in [0.05, 4]
          with beta = 0.15, for p1 = 5, 10, 20 (5832 runs)                     -> landscape_grid.csv, panel c
Runs already in the files are skipped.

    python appendix_stage1_initialization/run_landscape.py --output rerun      # a few minutes with 12 processes
    python appendix_stage1_initialization/run_landscape.py --studies random --output rerun
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
import self_test  # noqa: E402
from stage1 import HEURISTIC_START  # noqa: E402
from stage1_starts import MIXERS, random_starts, run_all  # noqa: E402

LENGTHS = (6, 7, 8)
RANDOM_DEPTHS, RANDOM_STARTS = (2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30), 30
GRID_DEPTHS, GRID_BETA = (5, 10, 20), HEURISTIC_START[2]
GRID_A = np.round(np.geomspace(0.1, 8.0, 18), 4).tolist()
GRID_B = np.round(np.geomspace(0.05, 4.0, 18), 4).tolist()


def random_jobs(seed):
    return [{"id": f"N{n}_{m}_p1{p}_run{k}", "length": n, "mixer": m, "p1": p, "run": k, "seed": seed,
             "start": s.tolist()}
            for m in MIXERS for n in LENGTHS for p in RANDOM_DEPTHS
            for k, s in enumerate(random_starts(seed, n, m, p, RANDOM_STARTS))]


def grid_jobs():
    return [{"id": f"N{n}_{m}_p1{p}_a{a}_b{b}", "length": n, "mixer": m, "p1": p, "a": a, "b": b,
             "start": [a / np.sqrt(p), b / np.sqrt(p), GRID_BETA]}
            for m in MIXERS for n in LENGTHS for p in GRID_DEPTHS for a in GRID_A for b in GRID_B]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--studies", nargs="+", choices=("random", "grid"), default=["random", "grid"])
    ap.add_argument("--seed", type=int, default=20261107, help="seed of the random starts")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--output", type=Path, default=HERE / "results")
    args = ap.parse_args()
    self_test.run()
    if "random" in args.studies:
        run_all(random_jobs(args.seed), args.output / "landscape_random.csv", args.workers)
    if "grid" in args.studies:
        run_all(grid_jobs(), args.output / "landscape_grid.csv", args.workers)


if __name__ == "__main__":
    main()
