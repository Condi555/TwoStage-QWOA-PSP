#!/usr/bin/env python3
"""Stage-I depth scan (paper figure fig:res_saw): feasible probability of the anchor state versus N and p1.

One Stage-I optimization (src/stage1.py, heuristic start) for every N = 5..13 and p1 = 5, 10, 20, 40, run in
parallel. Results are appended to <output>/stage1_depth.json as each run finishes; runs already in that file are
skipped, so an interrupted scan can be resumed with the same command. The longest run (N = 13, p1 = 40) takes
about 8 minutes.

    python exp1_saw_preparation/run_depth_scan.py
    python exp1_saw_preparation/run_depth_scan.py --lengths 5 6 7 --depths 5 10 --output scan_test
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
import self_test  # noqa: E402
from stage1 import run_stage1  # noqa: E402


def run(job):
    rec = run_stage1(*job)
    rec.pop("state")
    return rec


def write(records, path):
    records.sort(key=lambda r: (r["p1"], r["length"]))
    path.write_text(json.dumps(records, indent=1), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lengths", type=int, nargs="+", default=list(range(5, 14)))
    ap.add_argument("--depths", type=int, nargs="+", default=[5, 10, 20, 40])
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--output", type=Path, default=HERE / "results")
    args = ap.parse_args()
    self_test.run()
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "stage1_depth.json"
    records = json.loads(path.read_text(encoding="utf-8")) if path.exists() else []
    done = {(r["length"], r["p1"]) for r in records}
    jobs = [(n, p) for n in args.lengths for p in args.depths if (n, p) not in done]
    jobs.sort(key=lambda j: -(4 ** j[0]) * j[1])                  # largest runs first
    print(f"{len(jobs)} runs to do, {len(done)} already in {path.name}", flush=True)
    began = time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run, j) for j in jobs]
        for i, f in enumerate(as_completed(futures), 1):
            rec = f.result()
            records.append(rec)
            write(records, path)
            print(f"[{i}/{len(jobs)} {time.perf_counter() - began:.0f}s] N={rec['length']} p1={rec['p1']}: "
                  f"P_F={rec['p_feasible']:.4f}, iterations {rec['nit']}, {rec['stop_reason']}", flush=True)
    print(f"done -> {path}")


if __name__ == "__main__":
    main()
