#!/usr/bin/env python3
"""Paper figure fig:anchor_landscape: landscape of Stage I and selection of the favorable start (N = 6-8).

  a  random starts before optimization at (gamma sqrt(p1), t sqrt(p1)), colour = P_F of the start
  b  the same runs after optimization, colour = final P_F; dashed box = range of starts scanned in c
  c  fraction of the 18 settings (N x p1 x mixer) in which a grid start reaches the best P_F of the setting within
     0.01; blue contour = all 18 settings; star = favorable start (1, 1, 0.15)
The best P_F of a setting is the maximum over its grid and random runs.

Reads landscape_random.csv and landscape_grid.csv from --results, writes figures/fig_2_anchor_landscape.(png|pdf)
and prints the numbers quoted in the appendix.

    python appendix_stage1_initialization/plot_landscape.py
    python appendix_stage1_initialization/plot_landscape.py --results rerun --out rerun
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
from plot_style import letter, plt, save, style  # noqa: E402
from stage1 import HEURISTIC_START  # noqa: E402
from stage1_starts import read_rows  # noqa: E402

TOLERANCE = 0.01                            # a start succeeds if its final P_F is within this of the best
FLOOR = 1e-2                                # smaller scaled angles are drawn at this value (log axes)
RED, BLUE = "#B64342", "#0F4D92"
STAR = dict(marker="*", s=420, color="#FFD700", edgecolor="black", linewidths=1.5, zorder=8)


def setting(r):
    return r["mixer"], r["length"], r["p1"]


def cell_edges(centres):
    """Cell edges of a log-spaced grid: geometric midpoints, extended by half a step at both ends."""
    c = np.log(np.asarray(centres, dtype=float))
    mid = (c[1:] + c[:-1]) / 2
    return np.exp(np.concatenate(([c[0] - (mid[0] - c[0])], mid, [c[-1] + (c[-1] - mid[-1])])))


def outline(mask, x, y):
    """Cell edges that separate True cells of mask[i, j] (i along x, j along y) from False cells or the outside."""
    padded = np.pad(mask, 1, constant_values=False)
    segments = []
    for i, j in np.argwhere(mask):
        x0, x1, y0, y1 = x[i], x[i + 1], y[j], y[j + 1]
        for inside, segment in ((padded[i, j + 1], [(x0, y0), (x0, y1)]), (padded[i + 2, j + 1], [(x1, y0), (x1, y1)]),
                                (padded[i + 1, j], [(x0, y0), (x1, y0)]), (padded[i + 1, j + 2], [(x0, y1), (x1, y1)])):
            if not inside:
                segments.append(segment)
    return segments


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=HERE / "results", help="folder with the two csv files")
    ap.add_argument("--out", type=Path, default=HERE / "figures")
    args = ap.parse_args()
    runs, grid = read_rows(args.results / "landscape_random.csv"), read_rows(args.results / "landscape_grid.csv")

    settings = sorted({setting(r) for r in grid})
    best = {s: max(r["p_feasible"] for r in grid + runs if setting(r) == s) for s in settings}
    a_values, b_values = sorted({r["a"] for r in grid}), sorted({r["b"] for r in grid})
    hits = np.zeros((len(a_values), len(b_values)), dtype=int)
    for r in grid:
        hits[a_values.index(r["a"]), b_values.index(r["b"])] += r["p_feasible"] >= best[setting(r)] - TOLERANCE
    everywhere = hits == len(settings)

    def scaled(suffix):
        points = [[r[f"{k}_{suffix}"] * np.sqrt(r["p1"]) for k in ("gamma", "t")] for r in runs]
        return np.maximum(points, FLOOR)

    pf_start, pf_end = (np.array([r[k] for r in runs]) for k in ("p_feasible_start", "p_feasible"))
    a0, b0, beta0 = HEURISTIC_START
    ia, ib = (int(np.argmin(np.abs(np.log(v) - np.log(c)))) for v, c in ((a_values, a0), (b_values, b0)))
    print(f"random starts: {len(runs)} runs, mean P_F before optimization {100 * pf_start.mean():.1f}% "
          f"(uniform state {100 * np.mean([r['p_feasible_uniform'] for r in runs]):.1f}%), "
          f"{100 * np.mean(pf_end >= 0.9):.1f}% of the runs end with P_F >= 0.9")
    print(f"grid: {len(grid)} runs, {int(everywhere.sum())} of {hits.size} starts succeed in all {len(settings)} settings; "
          f"cell nearest to the favorable start (a, b) = ({a_values[ia]}, {b_values[ib]}); it and its eight neighbours "
          f"succeed in {hits[ia - 1:ia + 2, ib - 1:ib + 2].ravel().tolist()} settings")

    style(14)
    fig, axes = plt.subplots(1, 3, figsize=(21, 6.0))
    panels = ((scaled("start"), pf_start, r"^{(0)}",
               f"Random starts before optimization\n({len(runs)} starting points, mean $P_{{\\mathcal{{F}}}}$ = "
               f"{100 * pf_start.mean():.0f}%)"),
              (scaled("opt"), pf_end, r"^{*}",
               f"End points after optimization\n(only {100 * np.mean(pf_end >= 0.9):.0f}% of the starting points reach "
               "$P_{\\mathcal{F}}\\geq0.9$)"))
    for ax, (points, pf, mark, title) in zip(axes, panels):
        order = np.argsort(pf)                                         # high P_F drawn on top
        dots = ax.scatter(points[order, 0], points[order, 1], c=pf[order], cmap="viridis", norm=Normalize(0, 1), s=14,
                          alpha=0.8, linewidths=0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(FLOOR * 0.8, 60)
        ax.set_ylim(FLOOR * 0.8, 30)
        ax.set_xlabel(rf"$\gamma{mark}\sqrt{{p_1}}$")
        ax.set_ylabel(rf"$t{mark}\sqrt{{p_1}}$")
        ax.set_title(title, fontsize=13.5)
    axes[1].add_patch(Rectangle((a_values[0], b_values[0]), a_values[-1] - a_values[0], b_values[-1] - b_values[0],
                                fill=False, ls="--", lw=1.6, ec=RED, zorder=5))
    fig.colorbar(dots, ax=axes[:2], label=r"$P_{\mathcal{F}}$", fraction=0.025, pad=0.02)

    ax = axes[2]
    x, y = cell_edges(a_values), cell_edges(b_values)
    heat = ax.pcolormesh(x, y, hits.T / len(settings), cmap="magma", vmin=0, vmax=1, shading="flat", rasterized=True)
    ax.add_collection(LineCollection(outline(everywhere, x, y), colors=BLUE, linewidths=2.0, capstyle="projecting",
                                     zorder=6))
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(y[0], y[-1])
    ax.scatter([a0], [b0], **STAR)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\gamma^{(0)}\sqrt{p_1}$")
    ax.set_ylabel(r"$t^{(0)}\sqrt{p_1}$")
    ax.set_title(f"Consensus over {len(settings)} settings \n(blue contour: reaches the best in every setting)",
                 fontsize=13.5)
    fig.colorbar(heat, ax=ax, label="Fraction of settings", fraction=0.05, pad=0.03)
    for ax, tag in zip(axes, "abc"):
        letter(ax, tag, x=-0.15)
    fig.legend([Line2D([], [], color=RED, ls="--", lw=1.6),
                Line2D([], [], ls="", marker="*", color=STAR["color"], markeredgecolor="black", markersize=20)],
               ["Range of starts scanned in (c)",
                rf"Favorable start $(\gamma^{{(0)}}\sqrt{{p_1}},\,t^{{(0)}}\sqrt{{p_1}},\,\beta^{{(0)}})="
                rf"({a0:g},\,{b0:g},\,{beta0:g})$"],
               loc="lower center", ncol=2, fontsize=13, bbox_to_anchor=(0.5, -0.06))
    fig.subplots_adjust(bottom=0.2, wspace=0.42)
    save(fig, args.out, "fig_2_anchor_landscape")


if __name__ == "__main__":
    main()
