#!/usr/bin/env python3
"""Layer-by-layer replay of an optimized AQWOA circuit: how much feasible probability each layer loses or gains.

For one sequence of length N at depth p2, the optimized parameters theta* of AQWOA (method anchor_qwoa) are read
from results/results.csv and the circuit is applied again one layer at a time, starting from the anchor state.
After layer l (cost phase, then anchor mixer) the feasible probability P_F^(l) and the ground-state probability
P_GS^(l) are recorded; l = 0 is the anchor state itself. The cost phase is diagonal, so only the mixer changes P_F.
The intermediate layers are not optimized for any objective of their own: the replay shows how feasibility
evolves inside one optimized circuit, not what a shallower circuit could reach.

The sequence is drawn at random from the 50 sequences of that length (selection seed --select-seed), unless
--instance is given. The replay is checked against the stored final P_F and P_GS of that run. The same replay is
also done for all 50 sequences to summarize the per-layer change of P_F. No optimization is run.

    python exp2_whole_scheme/replay_layers.py                       # N = 11, p2 = 30, random sequence
    python exp2_whole_scheme/replay_layers.py --instance 7

Writes results/replay_layers_N{N}_p2_{p2}.json and figures/fig_replay_layers_N{N}_p2_{p2}.(pdf|png).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

HERE = Path(__file__).absolute().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
import problem  # noqa: E402
import stage2  # noqa: E402
from plot_style import grid_y, style  # noqa: E402

AQWOA_RED = "#B64342"


def replay(model, theta):
    """P_F and P_GS after every layer of AQWOA (l = 0 is the anchor state)."""
    mix = model.mixers["anchor"]
    psi = model.initial("anchor")
    pf, pgs = [], []
    for layer in range(len(theta) // 2 + 1):
        if layer:
            gamma, t = theta[2 * (layer - 1)], theta[2 * (layer - 1) + 1]
            psi = mix.apply(model.phase(gamma) * psi, t)
        prob = np.abs(psi) ** 2
        pf.append(float(prob[model.feasible].sum()))
        pgs.append(float(prob[model.x_star].sum()))
    return np.array(pf), np.array(pgs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--length", type=int, default=11)
    ap.add_argument("--p2", type=int, default=30)
    ap.add_argument("--instance", type=int, default=None, help="sequence index 0-49 (default: random)")
    ap.add_argument("--select-seed", type=int, default=20261215, help="seed of the random choice of the sequence")
    ap.add_argument("--results", type=Path, default=HERE / "results" / "results.csv")
    args = ap.parse_args()

    with open(args.results, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r["arm"] == "anchor_qwoa" and int(r["length"]) == args.length
                and int(r["p2"]) == args.p2]
    rows.sort(key=lambda r: int(r["instance"]))
    if len(rows) != 50:
        raise SystemExit(f"expected 50 AQWOA runs for N={args.length}, p2={args.p2}, found {len(rows)}")
    chosen = args.instance if args.instance is not None else int(np.random.default_rng(args.select_seed).integers(50))

    overlaps, contact = problem.geometry(args.length)
    anchor = np.load(ROOT / "exp1_saw_preparation" / "anchors" / f"anchor_N{args.length}.npz")["anchor"]
    curves = {}
    for r in rows:
        model = stage2.Model(r["sequence"], args.length, float(r["lambda"]), anchor, overlaps, contact)
        pf, pgs = replay(model, np.array(json.loads(r["theta_star"])))
        for name, got, stored in (("P_F", pf[-1], float(r["p_feasible"])), ("P_GS", pgs[-1], float(r["p_gs"]))):
            if abs(got - stored) > 1e-9:
                raise SystemExit(f"replay of {r['id']} does not reproduce the stored {name}: {got} vs {stored}")
        curves[int(r["instance"])] = (pf, pgs)

    pf, pgs = curves[chosen]
    row = rows[chosen]
    step = np.diff(pf)
    all_steps = np.concatenate([np.diff(c[0]) for c in curves.values()])
    total = np.array([c[0][-1] - c[0][0] for c in curves.values()])
    summary = {
        "length": args.length, "p2": args.p2, "instance": chosen, "sequence": row["sequence"], "id": row["id"],
        "selection": "given" if args.instance is not None else f"random, seed {args.select_seed}",
        "p_feasible_per_layer": pf.tolist(), "p_gs_per_layer": pgs.tolist(),
        "chosen": {"p_feasible_anchor": pf[0], "p_feasible_final": pf[-1], "total_change": pf[-1] - pf[0],
                   "mean_change_per_layer": float(step.mean()), "largest_loss_in_one_layer": float(step.min()),
                   "largest_gain_in_one_layer": float(step.max()), "layers_losing": int((step < 0).sum()),
                   "minimum_p_feasible": float(pf.min()), "layer_of_minimum": int(pf.argmin())},
        "all_50_sequences": {"total_change_mean": float(total.mean()), "total_change_min": float(total.min()),
                             "total_change_max": float(total.max()),
                             "per_layer_change_mean": float(all_steps.mean()),
                             "per_layer_change_median": float(np.median(all_steps)),
                             "per_layer_abs_change_median": float(np.median(np.abs(all_steps))),
                             "per_layer_change_p5": float(np.percentile(all_steps, 5)),
                             "per_layer_change_p95": float(np.percentile(all_steps, 95)),
                             "min_p_feasible_any_layer": float(min(c[0].min() for c in curves.values()))}}
    out_json = HERE / "results" / f"replay_layers_N{args.length}_p2_{args.p2}.json"
    out_json.write_text(json.dumps(summary, indent=1), encoding="utf-8")

    style()                                       # same house style as fig_exp1_saw_integer (Arial 13 pt)
    # Math stays in the default sans style (DejaVu Sans italic, calligraphic F from cmsy10); only \mathtt is
    # remapped to Computer Modern math italic, so $\mathtt{l}$ gives a serif l with a hook for the layer index.
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "DejaVu Sans",
                         "mathtext.it": "DejaVu Sans:italic", "mathtext.bf": "DejaVu Sans:bold",
                         "mathtext.sf": "DejaVu Sans", "mathtext.cal": "cmsy10", "mathtext.tt": "cmmi10"})
    layers = np.arange(pf.size)
    fig, ax1 = plt.subplots(figsize=(6.5, 4.3))
    for k, (other, _) in curves.items():
        if k != chosen:
            ax1.plot(layers, other, color="#9e9e9e", lw=0.8, alpha=0.45, zorder=1)
    all_pf = np.array([c[0] for c in curves.values()])
    ax1.plot(layers, np.median(all_pf, axis=0), color="black", ls="--", lw=1.8, zorder=2)
    ax1.plot(layers, pf, color=AQWOA_RED, marker="o", ms=5, lw=1.9, zorder=3)
    ax1.set_ylabel(r"Feasible probability $P_{\mathcal{F}}^{(\mathtt{l})}$ (%)")
    ax1.set_ylim(np.floor((all_pf.min() - 0.025) * 100) / 100, 1.0)
    grid_y(ax1)
    ax1.legend([plt.Line2D([], [], color=AQWOA_RED, marker="o", ms=5, lw=1.9),
                plt.Line2D([], [], color="black", ls="--", lw=1.8),
                plt.Line2D([], [], color="#9e9e9e", lw=1.2)],
               [f"Sequence {row['sequence']}", "Median of 50 sequences", "Other 49 sequences"],
               loc="lower center", bbox_to_anchor=(0.62, 0.0), fontsize=11.5, handlelength=2.2,
               labelspacing=0.35)
    med_end = float(np.median(all_pf[:, -1]))
    last = layers[-1]
    ax1.annotate(f"{100 * pf[0]:.2f}%", (0, pf[0]), xytext=(6, 3), textcoords="offset points",
                 fontsize=11, color="black", va="bottom")
    ax1.annotate(f"{100 * med_end:.2f}%", (last, med_end), xytext=(5, 4), textcoords="offset points",
                 fontsize=11, color="black", va="bottom")
    ax1.annotate(f"{100 * pf[-1]:.2f}%", (last, pf[-1]), xytext=(5, -4), textcoords="offset points",
                 fontsize=11, color=AQWOA_RED, va="top")
    ax1.set_xlim(-1.5, last + 5.5)
    ax1.set_xlabel(r"Layer $\mathtt{l}$")
    ax1.set_xticks(range(0, pf.size, 5))
    ax1.yaxis.set_major_locator(plt.MultipleLocator(0.05))
    ax1.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{100 * v:.0f}"))   # axis in percent
    fig.tight_layout()
    out_fig = HERE / "figures"
    for ext in ("pdf", "png"):
        fig.savefig(out_fig / f"fig_replay_layers_N{args.length}_p2_{args.p2}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.05)
    print(json.dumps({k: v for k, v in summary.items() if not k.endswith("per_layer")}, indent=1))


if __name__ == "__main__":
    main()
