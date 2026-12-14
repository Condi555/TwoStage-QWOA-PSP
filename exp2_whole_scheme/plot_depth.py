#!/usr/bin/env python3
"""Paper figure fig:depth: mean P_F (top) and P_GS (bottom, log scale) of the four methods versus p2, N = 9, 10, 11.

Points are means over the 50 sequences of each length; dotted lines in the top row are the initial P_F of the
anchor and uniform states. Reads results/results.csv; writes figures/fig_framework_depth_N9-11.(png|pdf).

    python exp2_whole_scheme/plot_depth.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
import plot_style as ps  # noqa: E402
from plot_style import plt  # noqa: E402
from stage2 import LABELS  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

LENGTHS = [9, 10, 11]
DEPTHS = [5, 10, 20, 30]


def line_kw(method):
    st = ps.method_style(method, highlight_aqwoa=True)
    kw = dict(ls="--" if method.startswith("uniform") else "-", color=st["color"], marker=st["marker"],
              mfc=st["mfc"], mec=st["mec"], ms=7, mew=1.5, lw=1.6, zorder=3)
    if method == "anchor_qwoa":
        kw.update(lw=2.4, ms=8, zorder=6)
    return kw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=HERE / "results" / "results.csv")
    ap.add_argument("--out", type=Path, default=HERE / "figures")
    args = ap.parse_args()
    d = pd.read_csv(args.results)

    ps.style(13)
    fig, axes = plt.subplots(2, len(LENGTHS), figsize=(13, 6.2), sharex=True, sharey="row")
    for col, n in enumerate(LENGTHS):
        dn = d[d.length == n]
        for row, metric in enumerate(("p_feasible", "p_gs")):
            ax = axes[row, col]
            if metric == "p_feasible":
                for arm, color in (("anchor_qwoa", ps.INIT_ANCHOR), ("uniform_integer", ps.INIT_UNIFORM)):
                    ax.axhline(100 * dn[dn.arm == arm].p_feasible_init.iloc[0], ls=":", color=color, lw=1.9,
                               zorder=1)
            for method in LABELS:
                m = 100 * dn[dn.arm == method].groupby("p2")[metric].mean().reindex(DEPTHS).values
                ax.plot(DEPTHS, m, **line_kw(method))
            if metric == "p_gs":
                ax.set_yscale("log")
                ax.set_ylim(0.01, 100)
                ax.set_yticks([0.01, 0.1, 1, 10, 100])
                ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
                ax.set_xlabel("Stage II depth $p_2$")
            else:
                ax.set_ylim(0, 108)
                ax.set_yticks(range(0, 101, 20))
                ax.set_title(f"$N={n}$", fontsize=14)
            ax.set_xticks(DEPTHS)
            ax.set_xlim(2, 33)
            ps.grid_y(ax)
            ps.letter(ax, "abcdefghijkl"[row * len(LENGTHS) + col], x=-0.29 if col == 0 else -0.08)
    axes[0, 0].set_ylabel(r"Feasible probability $P_{\mathcal{F}}$ (%)")
    axes[1, 0].set_ylabel(r"Ground-state probability $P_{\mathrm{GS}}$ (%)")
    handles = [Line2D([], [], **{k: v for k, v in line_kw(m).items() if k != "zorder"}) for m in LABELS]
    labels = list(LABELS.values())
    handles += [Line2D([], [], color=ps.INIT_ANCHOR, ls=":", lw=1.9),
                Line2D([], [], color=ps.INIT_UNIFORM, ls=":", lw=1.9)]
    labels += [r"Initial $P_{\mathcal{F}}$, anchor state", r"Initial $P_{\mathcal{F}}$, uniform state"]
    fig.legend(handles, labels, loc="lower center", ncol=len(labels), fontsize=10, frameon=False, handlelength=2.2,
               handletextpad=0.5, columnspacing=1.1, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=0.8, h_pad=1.0)
    ps.save(fig, args.out, "fig_framework_depth_N9-11")


if __name__ == "__main__":
    main()
