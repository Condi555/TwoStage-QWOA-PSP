#!/usr/bin/env python3
"""Stage I for the main experiment: prepare the anchor state |r> for N = 6..11 with p1 = 20 (about 15 s).

NVQWOA with the integer mixer, minimizing <Q_I> from the heuristic start (see src/stage1.py). The anchor state
depends only on N, so it is prepared once per length and shared by every sequence in exp2_whole_scheme.

Writes, for every N, <output>/anchor_N<N>.npz with
    anchor  the complex state vector |r> (length 4^(N-3), big-endian turn order)
    theta   the optimized (gamma, t, beta)
and <output>/stage1_anchors.json with the optimization record of every length.

    python exp1_saw_preparation/prepare_anchors.py
    python exp1_saw_preparation/prepare_anchors.py --output my_anchors
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
import problem  # noqa: E402
import self_test  # noqa: E402
from stage1 import run_stage1  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lengths", type=int, nargs="+", default=[6, 7, 8, 9, 10, 11])
    ap.add_argument("--p1", type=int, default=20, help="Stage-I depth (default 20)")
    ap.add_argument("--output", type=Path, default=HERE / "anchors")
    args = ap.parse_args()
    self_test.run()
    args.output.mkdir(parents=True, exist_ok=True)
    began = time.perf_counter()
    summary = []
    for n in args.lengths:
        overlaps, _ = problem.geometry(n)
        rec = run_stage1(n, args.p1, overlaps)
        np.savez(args.output / f"anchor_N{n}.npz", anchor=rec.pop("state"), theta=np.array(rec["theta"]))
        summary.append(rec)
        print(f"N={n}: theta*=({', '.join(f'{v:.6f}' for v in rec['theta'])}), iterations {rec['nit']}, "
              f"P_F(|r>)={rec['p_feasible']:.5f} (uniform state {rec['uniform_p_feasible']:.4f})  "
              f"[{time.perf_counter() - began:.0f}s]", flush=True)
    (args.output / "stage1_anchors.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(f"saved {len(summary)} anchor states to {args.output}")


if __name__ == "__main__":
    main()
