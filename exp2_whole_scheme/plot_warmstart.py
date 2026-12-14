#!/usr/bin/env python3
"""Warm-start figure: anchor state versus uniform state as the initial state of Stage II with the integer mixer.

Left P_F, right P_GS (log scale), x axis N = 6..11, at one Stage-II depth (default p2 = 20). Points are means over
the 50 sequences of each length, error bars +/- one SD (lower bars reaching the bottom of the log axis are cut
there). Dotted lines: initial P_F of the anchor and uniform states. Reads results/results.csv; writes
figures/fig_warmstart_p2_<p2>_integer.(png|pdf).

    python exp2_whole_scheme/plot_warmstart.py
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

LENGTHS = [6, 7, 8, 9, 10, 11]
METRICS = [("p_feasible", r"Feasible probability $P_{\mathcal{F}}$ (%)"),
           ("p_gs", r"Ground-state probability $P_{\mathrm{GS}}$ (%)")]
LOG_FLOOR = 0.005                       # bottom of the log-scale P_GS axis
SERIES = (("uniform_integer", "--"), ("anchor_integer", "-"))


def series(d, arm, metric, floor=0.0):
    """Mean and SD (ddof = 1) over sequences, in percent; the lower error bar is clipped at `floor`."""
    g = d[d.arm == arm].groupby("length")[metric]
    m = 100 * g.mean().reindex(LENGTHS).values
    sd = 100 * g.std(ddof=1).reindex(LENGTHS).values
    return m, np.vstack([np.minimum(sd, m - floor), sd])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p2", type=int, default=20)
    ap.add_argument("--results", type=Path, default=HERE / "results" / "results.csv")
    ap.add_argument("--out", type=Path, default=HERE / "figures")
    args = ap.parse_args()
    d = pd.read_csv(args.results)
    d = d[d.p2 == args.p2]

    ps.style(13)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
    for i, (ax, (metric, ylabel)) in enumerate(zip(axes, METRICS)):
        if metric == "p_feasible":
            for arm, color in (("anchor_integer", ps.INIT_ANCHOR), ("uniform_integer", ps.INIT_UNIFORM)):
                init = [100 * d[(d.arm == arm) & (d.length == n)].p_feasible_init.mean() for n in LENGTHS]
                ax.plot(LENGTHS, init, ls=":", color=color, lw=1.9, zorder=1)
        for arm, ls in SERIES:
            st = ps.method_style(arm)
            m, err = series(d, arm, metric, LOG_FLOOR if metric == "p_gs" else 0.0)
            print(f"{arm} {metric}: mean {np.round(m, 2).tolist()}")
            ax.errorbar(LENGTHS, m, yerr=err, ls=ls, color=st["color"], marker=st["marker"], mfc=st["mfc"],
                        mec=st["mec"], ms=7, mew=1.5, lw=1.6, capsize=3, elinewidth=1.1,
                        zorder=3 if ls == "--" else 4)
        if metric == "p_gs":
            ax.set_yscale("log")
            ax.set_ylim(LOG_FLOOR, 100)
            ax.set_yticks([0.01, 0.1, 1, 10, 100])
            ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
        else:
            ax.set_ylim(0, 108)
            ax.set_yticks(range(0, 101, 20))
        ax.set_ylabel(ylabel)
        ax.set_xticks(LENGTHS)
        ax.set_xlim(5.6, 11.4)
        ax.set_xlabel("Chain length $N$")
        ps.grid_y(ax)
        ps.letter(ax, "ab"[i], x=-0.2)
    handles = [Line2D([], [], ls=ls, lw=1.6, ms=7, mew=1.5, **ps.method_style(arm)) for arm, ls in SERIES]
    labels = [LABELS[arm] for arm, _ in SERIES]
    handles += [Line2D([], [], color=ps.INIT_ANCHOR, ls=":", lw=1.9),
                Line2D([], [], color=ps.INIT_UNIFORM, ls=":", lw=1.9)]
    labels += [r"Initial $P_{\mathcal{F}}$, anchor state", r"Initial $P_{\mathcal{F}}$, uniform state"]
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=11, frameon=False, handlelength=2.6,
               columnspacing=1.8, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=4.0)
    ps.save(fig, args.out, f"fig_warmstart_p2_{args.p2}_integer")


if __name__ == "__main__":
    main()
