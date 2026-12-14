#!/usr/bin/env python3
"""Mean +/- SD (%) of P_GS and P_F for the four methods at every N and p2 (a complete overview of results.csv).

Writes tables/mean_sd.md (Markdown, best mean per row in bold) and tables/mean_sd.csv.

    python exp2_whole_scheme/table_mean_sd.py
    python exp2_whole_scheme/table_mean_sd.py --results results_seed20261213/results.csv --out results_seed20261213
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parent / "src"))
from stage2 import LABELS  # noqa: E402


def table(d, metric, digits):
    g = d.groupby(["length", "p2", "arm"])[metric]
    mean, sd = 100 * g.mean().unstack(), 100 * g.std(ddof=1).unstack()
    lines = ["| $N$ | $p_2$ | " + " | ".join(LABELS.values()) + " |", "|---|---|" + "---|" * len(LABELS)]
    for (n, p2), row in mean.iterrows():
        best = row[list(LABELS)].idxmax()
        cells = []
        for a in LABELS:
            c = f"{row[a]:.{digits}f} ± {sd.loc[(n, p2), a]:.{digits}f}"
            cells.append(f"**{c}**" if a == best else c)
        lines.append(f"| {n} | {p2} | " + " | ".join(cells) + " |")
    return "\n".join(lines), pd.concat({"mean": mean, "sd": sd}, axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=HERE / "results" / "results.csv")
    ap.add_argument("--out", type=Path, default=HERE / "tables")
    args = ap.parse_args()
    d = pd.read_csv(args.results)
    n_seq = d.groupby(["length", "p2", "arm"]).size()
    assert n_seq.nunique() == 1, "unequal numbers of sequences"
    md_gs, csv_gs = table(d, "p_gs", 2)
    md_f, csv_f = table(d, "p_feasible", 1)
    head = (f"Stage II on the turn register, cost Q_II, p1 = 20; mean ± SD over {n_seq.iloc[0]} sequences per "
            "length, in %. Best mean per row in bold.\n")
    text = f"{head}\n## Ground-state probability P_GS\n\n{md_gs}\n\n## Feasible probability P_F\n\n{md_f}\n"
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "mean_sd.md").write_text(text, encoding="utf-8")
    pd.concat({"p_gs": csv_gs, "p_feasible": csv_f}, axis=1).round(4).to_csv(args.out / "mean_sd.csv")
    print(text)
    print(f"saved {args.out / 'mean_sd.md'} and mean_sd.csv")


if __name__ == "__main__":
    main()
