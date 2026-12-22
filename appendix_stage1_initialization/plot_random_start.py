#!/usr/bin/env python3
"""Paper figure fig:random_start: final P_F of Stage I from 30 random starts per chain length.

Grey dots: single runs; black: mean +/- SD; dashed: feasible fraction of the uniform state. Reads
results/random_start.csv, writes figures/fig_appendix_random_start.(png|pdf) and prints, for every N, the mean and
median P_F and how far the median lies above the uniform state (the numbers quoted in the appendix).

    python appendix_stage1_initialization/plot_random_start.py
    python appendix_stage1_initialization/plot_random_start.py --results rerun/random_start.csv --out rerun
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
from plot_style import grid_y, plt  # noqa: E402
from stage1_starts import read_rows  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=HERE / "results" / "random_start.csv")
    ap.add_argument("--out", type=Path, default=HERE / "figures")
    args = ap.parse_args()
    rows = read_rows(args.results)

    # drawn at its printed size for one column, hence smaller fonts and lines than plot_style.style()
    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 8,
                         "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.8,
                         "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5,
                         "ytick.major.size": 2.5, "legend.frameon": False, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(3.4, 2.7))
    rng = np.random.default_rng(1)                                    # horizontal jitter
    lengths = sorted({r["length"] for r in rows})
    means, sds, uniform = [], [], []
    for n in lengths:
        runs = [r for r in rows if r["length"] == n]
        pf = np.array([r["p_feasible"] for r in runs])
        ax.scatter(n + rng.uniform(-0.17, 0.17, pf.size), pf, s=5, color="#9e9e9e", alpha=0.6, lw=0, zorder=2)
        means.append(pf.mean())
        sds.append(pf.std(ddof=1))
        uniform.append(runs[0]["p_feasible_uniform"])
        print(f"N={n:2d}: {pf.size} runs, mean P_F {100 * means[-1]:.2f}%, median {100 * np.median(pf):.2f}%, "
              f"uniform {100 * uniform[-1]:.2f}%, median - uniform {100 * (np.median(pf) - uniform[-1]):.2f} points")
    mean_line = ax.errorbar(lengths, means, yerr=sds, color="black", marker="o", ms=3.5, lw=1.0, elinewidth=0.8,
                            capsize=2, zorder=4)
    uniform_line, = ax.plot(lengths, uniform, color="#767676", ls="--", lw=1.0, marker="v", ms=3.5, zorder=3)
    ax.set_ylim(0, 1.04)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xticks(lengths)
    ax.set_xlabel(r"Chain length $N$", fontsize=9)
    ax.set_ylabel(r"Feasible probability $P_{\mathcal{F}}$", fontsize=9)
    grid_y(ax)
    fig.legend([mean_line.lines[0], uniform_line], [r"Random start (mean $\pm$ SD, 30 runs)", "Uniform state"],
               loc="lower center", ncol=2, fontsize=7.5, handlelength=1.8, handletextpad=0.5, columnspacing=1.0,
               bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.15, right=0.98, top=0.97, bottom=0.24)
    args.out.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(args.out / f"fig_appendix_random_start.{ext}", dpi=300)
    print(f"saved {args.out / 'fig_appendix_random_start'}.(png|pdf)")


if __name__ == "__main__":
    main()
