#!/usr/bin/env python3
"""Paper figure fig:res_saw: feasible probability P_F of the Stage-I anchor state versus N for p1 = 5, 10, 20, 40.

Reads results/stage1_depth.json (written by run_depth_scan.py) and writes figures/fig_exp1_saw_depth.(png|pdf|svg).

    python exp1_saw_preparation/plot_stage1_depth.py
    python exp1_saw_preparation/plot_stage1_depth.py --results scan_test/stage1_depth.json --out scan_test
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
from plot_style import grid_y, plt, save, style  # noqa: E402

DEPTH_COLORS = ((5, "#EDB2AD"), (10, "#C9564F"), (20, "#8A2726"), (40, "#272727"))  # darker = deeper


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=HERE / "results" / "stage1_depth.json")
    ap.add_argument("--out", type=Path, default=HERE / "figures")
    args = ap.parse_args()
    runs = {(r["p1"], r["length"]): r for r in json.loads(args.results.read_text(encoding="utf-8"))}

    style()
    fig, ax = plt.subplots(figsize=(5.4, 4.3))
    for p1, color in DEPTH_COLORS:
        lengths = sorted(n for p, n in runs if p == p1)
        if not lengths:
            continue
        ax.plot(lengths, [runs[p1, n]["p_feasible"] for n in lengths], color=color, lw=2.0, marker="s", ms=6,
                label=rf"$p_1 = {p1}$")
    ax.set_ylim(0.85, 1.005)
    ax.set_xticks(range(5, 14))
    ax.set_xlabel("Chain length $N$")
    ax.set_ylabel(r"Feasible probability $P_{\mathcal{F}}$")
    ax.legend(loc="lower left", fontsize=12, frameon=False)
    grid_y(ax)
    fig.tight_layout()
    save(fig, args.out, "fig_exp1_saw_depth", ("png", "pdf", "svg"))


if __name__ == "__main__":
    main()
