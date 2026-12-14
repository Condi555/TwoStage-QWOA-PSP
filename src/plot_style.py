"""Figure style shared by the plotting scripts (they read saved results only and never re-run simulations)."""
from __future__ import annotations

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

MIXER_COLOR = {"integer": "#42949E", "anchor": "#B64342"}
MIXER_MARKER = {"integer": "s", "anchor": "D"}
BASELINE = "#7FB3BA"                         # light teal for the three comparison methods in the framework figures
INIT_ANCHOR, INIT_UNIFORM = "#D98A0B", "#7a7a7a"   # dotted lines: initial P_F of the anchor and uniform states
STRIP_SEED = 20261107                        # horizontal jitter of the strip plots


def style(font_size=13):
    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": font_size,
                         "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 1.6,
                         "xtick.major.width": 1.4, "ytick.major.width": 1.4, "legend.frameon": False,
                         "svg.fonttype": "none", "pdf.fonttype": 42})


def method_style(method, highlight_aqwoa=False):
    """Colour by mixer, marker by mixer, filled marker for the anchor initial state.

    With highlight_aqwoa, every method except AQWOA is drawn in BASELINE (marker and fill unchanged)."""
    init, mixer = method.split("_", 1)                     # e.g. "uniform", "anchor_mixer"
    mixer = "anchor" if mixer in ("anchor_mixer", "qwoa") else mixer
    c = MIXER_COLOR[mixer]
    st = dict(color=c, marker=MIXER_MARKER[mixer], mfc=c if init == "anchor" else "white", mec=c)
    if highlight_aqwoa and method != "anchor_qwoa":
        st = dict(st, color=BASELINE, mec=BASELINE, mfc="white" if st["mfc"] == "white" else BASELINE)
    return st


def letter(ax, text, x=-0.16):
    ax.text(x, 1.04, text, transform=ax.transAxes, fontweight="bold", fontsize=17, va="bottom")


def grid_y(ax):
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)


def paired_strips(ax, values, methods, positions, pairs, rng, styles, labels, scale=100.0):
    """values[method] = {sequence: value}; one dot per sequence, grey lines join the same sequence in paired
    methods, black diamond = mean +/- SD (ddof = 1)."""
    ids = sorted(values[methods[0]])
    jit = {a: dict(zip(ids, rng.uniform(-0.09, 0.09, len(ids)))) for a in methods}
    for a, b in pairs:
        for i in ids:
            ax.plot([positions[a] + jit[a][i], positions[b] + jit[b][i]],
                    [scale * values[a][i], scale * values[b][i]], color="#c4c4c4", lw=0.55, zorder=1)
    for a in methods:
        v = scale * np.array([values[a][i] for i in ids])
        st = styles[a]
        ax.scatter([positions[a] + jit[a][i] for i in ids], v, s=20, marker=st["marker"], facecolor=st["mfc"],
                   edgecolor=st["mec"], linewidths=1.0, zorder=2)
        ax.errorbar(positions[a], v.mean(), yerr=v.std(ddof=1), fmt="D", color="black", ms=7, capsize=4,
                    elinewidth=1.5, capthick=1.5, zorder=4)
    ax.set_xticks([positions[a] for a in methods])
    ax.set_xticklabels([labels[a].replace(" + ", " +\n") for a in methods], fontsize=11)
    grid_y(ax)


def save(fig, out_dir, name, extensions=("png", "pdf")):
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in extensions:
        fig.savefig(out_dir / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"saved {out_dir / name}.({'|'.join(extensions)})")
