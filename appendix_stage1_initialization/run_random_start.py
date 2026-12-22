#!/usr/bin/env python3
"""Appendix study 1 (paper figure fig:random_start): Stage I from random starting points.

NVQWOA with the integer mixer at p1 = 20 for N = 5..13, 30 random starts per length (270 runs), drawn uniformly
from gamma in [0, 2 pi], t in [0, pi], beta in [0, 1]. Writes <output>/random_start.csv, one row per run; runs
already in the file are skipped. N = 13 takes most of the time (about 5 of the 6.4 CPU hours).

    python appendix_stage1_initialization/run_random_start.py --lengths 5 6 7 8 --output scan_test     # seconds
    python appendix_stage1_initialization/run_random_start.py --output rerun
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
import self_test  # noqa: E402
from stage1_starts import random_starts, run_all  # noqa: E402

MIXER, P1 = "integer", 20


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lengths", type=int, nargs="+", default=list(range(5, 14)))
    ap.add_argument("--starts", type=int, default=30, help="random starts per length")
    ap.add_argument("--seed", type=int, default=20261107)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--output", type=Path, default=HERE / "results")
    args = ap.parse_args()
    self_test.run()
    jobs = [{"id": f"N{n}_{MIXER}_p1{P1}_run{k}", "length": n, "mixer": MIXER, "p1": P1, "run": k,
             "seed": args.seed, "start": s.tolist()}
            for n in args.lengths for k, s in enumerate(random_starts(args.seed, n, MIXER, P1, args.starts))]
    run_all(jobs, args.output / "random_start.csv", args.workers)


if __name__ == "__main__":
    main()
