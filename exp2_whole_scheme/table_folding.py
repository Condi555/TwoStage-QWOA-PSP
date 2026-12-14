#!/usr/bin/env python3
"""Paper table tab:folding: P_F and P_GS (%) of the four methods at one Stage-II depth (default p2 = 30).

Rows: Standard QWOA, Anchor + Integer mixer, Uniform + Anchor mixer, AQWOA; columns N = 6..11. Each entry is the
mean over the 50 sequences of that length with the sample SD (ddof = 1) in parentheses, two decimals; the best
mean per column is bold. Reads results/results.csv and writes tables/tab_folding_p2_<p2>.tex.

    python exp2_whole_scheme/table_folding.py
    python exp2_whole_scheme/table_folding.py --p2 20
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
from stage2 import LABELS  # noqa: E402

LENGTHS = [6, 7, 8, 9, 10, 11]
METRICS = [("p_feasible", r"$P_{\mathcal{F}}$"), ("p_gs", r"$P_{\mathrm{GS}}$")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p2", type=int, default=30)
    ap.add_argument("--results", type=Path, default=HERE / "results" / "results.csv")
    ap.add_argument("--out", type=Path, default=HERE / "tables")
    args = ap.parse_args()

    d = pd.read_csv(args.results)
    d = d[d.p2 == args.p2]
    lines = [r"\begin{table*}[!t]", r"\centering",
             rf"\caption{{Stage-II comparison at $p_2={args.p2}$. Each entry gives the mean over the 50 sequences of "
             r"each length, with the standard deviation in parentheses (in \%). The best mean per column is in bold.}",
             r"\label{tab:folding}",
             r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}ll cccccc@{}}", r"\toprule",
             " & Method & " + " & ".join(f"$N={n}$" for n in LENGTHS) + r" \\", r"\midrule"]
    for k, (metric, label) in enumerate(METRICS):
        stats = {arm: d[d.arm == arm].groupby("length")[metric].agg(["mean", "std", "count"]) * [100, 100, 1]
                 for arm in LABELS}
        for arm in LABELS:
            assert (stats[arm]["count"].reindex(LENGTHS) == 50).all(), f"{arm}: expected 50 sequences per length"
        best = {n: max(round(stats[arm].loc[n, "mean"], 2) for arm in LABELS) for n in LENGTHS}
        for j, (arm, name) in enumerate(LABELS.items()):
            lead = rf"\multirow{{4}}{{*}}{{{label}}}" if j == 0 else ""
            name = rf"\textbf{{{name}}}" if arm == "anchor_qwoa" else name
            cells = []
            for n in LENGTHS:
                m, s = stats[arm].loc[n, "mean"], stats[arm].loc[n, "std"]
                cell = f"{m:.2f}"
                if round(m, 2) == best[n]:
                    cell = rf"\textbf{{{cell}}}"
                cells.append(rf"{cell} {{\scriptsize({s:.2f})}}")
            lines.append(f"{lead} & {name} & " + " & ".join(cells) + r" \\")
        lines.append(r"\midrule" if k == 0 else r"\bottomrule")
    lines += [r"\end{tabular*}", r"\end{table*}"]
    tex = "\n".join(lines) + "\n"

    args.out.mkdir(parents=True, exist_ok=True)
    out = args.out / f"tab_folding_p2_{args.p2}.tex"
    out.write_text(tex, encoding="utf-8")
    print(tex)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
