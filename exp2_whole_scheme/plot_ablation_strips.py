#!/usr/bin/env python3
"""Paper figure fig:ablation: per-sequence P_F (top) and P_GS (bottom) of the four methods, one column per N.

Default N = 6, 7, 8 at p2 = 20. One dot per sequence; grey lines join the same sequence under the uniform and
anchor initial states with the same mixer; black diamonds are mean +/- SD; dotted lines in the top row are the
initial P_F of the anchor and uniform states. Reads results/results.csv; writes
figures/fig_framework_strips_N<first>-<last>_p2_<p2>.(png|pdf).

    python exp2_whole_scheme/plot_ablation_strips.py
    python exp2_whole_scheme/plot_ablation_strips.py --lengths 9 10 11
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
import plot_style as ps  # noqa: E402
from plot_style import plt  # noqa: E402
from stage2 import LABELS  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

METHODS = list(LABELS)
POSITIONS = {"uniform_integer": 0, "anchor_integer": 1, "uniform_anchor_mixer": 2.6, "anchor_qwoa": 3.6}
PAIRS = [("uniform_integer", "anchor_integer"), ("uniform_anchor_mixer", "anchor_qwoa")]
STYLES = {m: ps.method_style(m, highlight_aqwoa=True) for m in METHODS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lengths", type=int, nargs="+", default=[6, 7, 8])
    ap.add_argument("--p2", type=int, default=20)
    ap.add_argument("--results", type=Path, default=HERE / "results" / "results.csv")
    ap.add_argument("--out", type=Path, default=HERE / "figures")
    args = ap.parse_args()

    d = pd.read_csv(args.results)
    d = d[(d.p2 == args.p2) & d.length.isin(args.lengths) & d.arm.isin(METHODS)]
    gs_top = 100 * d.p_gs.max()
    gs_top = 10 * np.ceil(1.05 * gs_top / 10)                       # top of the P_GS axis

    ps.style()
    rng = np.random.default_rng(ps.STRIP_SEED)
    cols = len(args.lengths)
    fig, axes = plt.subplots(2, cols, figsize=(16 / 3 * cols, 7.4), sharey="row", squeeze=False)
    for col, n in enumerate(args.lengths):
        dn = d[d.length == n]
        for row, (metric, label) in enumerate((("p_feasible", r"Feasible probability $P_{\mathcal{F}}$ (%)"),
                                               ("p_gs", r"Ground-state probability $P_{\mathrm{GS}}$ (%)"))):
            ax = axes[row, col]
            values = {m: dict(zip(dn[dn.arm == m].instance, dn[dn.arm == m][metric])) for m in METHODS}
            ps.paired_strips(ax, values, METHODS, POSITIONS, PAIRS, rng, STYLES, LABELS)
            if row == 0:
                for arm, color in (("anchor_qwoa", ps.INIT_ANCHOR), ("uniform_integer", ps.INIT_UNIFORM)):
                    ax.axhline(100 * dn[dn.arm == arm].p_feasible_init.iloc[0], color=color, ls=":", lw=1.9,
                               zorder=0)
                ax.set_title(f"$N = {n}$", fontsize=14)
                ax.set_ylim(0, 105)
            else:
                ax.set_ylim(-0.03 * gs_top, gs_top)
            if col == 0:
                ax.set_ylabel(label)
        ps.letter(axes[0, col], "abcdef"[col])
        ps.letter(axes[1, col], "abcdef"[cols + col])
    handles = [Line2D([], [], ls="", ms=8, **STYLES[m]) for m in METHODS]
    handles += [Line2D([], [], ls="", marker="D", color="black", ms=7),
                Line2D([], [], color=ps.INIT_ANCHOR, ls=":", lw=1.9),
                Line2D([], [], color=ps.INIT_UNIFORM, ls=":", lw=1.9)]
    labels = list(LABELS.values()) + ["Mean ± SD", r"Initial $P_{\mathcal{F}}$, anchor state",
                                      r"Initial $P_{\mathcal{F}}$, uniform state"]
    fig.legend(handles, labels, loc="lower center", ncol=7, fontsize=11, bbox_to_anchor=(0.5, -0.03))
    fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=1.6)
    ps.save(fig, args.out, f"fig_framework_strips_N{args.lengths[0]}-{args.lengths[-1]}_p2_{args.p2}")


if __name__ == "__main__":
    main()
