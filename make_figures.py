"""
Step 5. Draw the figures.

Input:  results/ranked_variants.csv
Output: figures/pjl_vs_european.png   risk allele frequency, PJL against European mean
        figures/top_variants.png      the variants enriched in PJL, as a bar chart
"""

import argparse

import matplotlib
matplotlib.use("Agg")  # no display needed
import matplotlib.pyplot as plt
import pandas as pd


def scatter_pjl_vs_european(df: pd.DataFrame, path: str) -> None:
    fig, ax = plt.subplots(figsize=(6, 6))

    rest = df[~df["enriched_in_pjl"]]
    hits = df[df["enriched_in_pjl"]]

    ax.scatter(rest["eur_mean"], rest["PJL"], s=18, alpha=0.5,
               color="#9aa0a6", label="other variants")
    ax.scatter(hits["eur_mean"], hits["PJL"], s=34,
               color="#c5221f", label="common in PJL, rare in Europe")

    ax.plot([0, 1], [0, 1], linewidth=1, color="#cccccc", zorder=0)
    ax.set_xlabel("Risk allele frequency, European mean")
    ax.set_ylabel("Risk allele frequency, PJL (Punjabi, Lahore)")
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("Type 2 diabetes risk alleles: Punjabi against European")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def bar_top_variants(df: pd.DataFrame, path: str, n: int = 20) -> None:
    hits = df[df["enriched_in_pjl"]].head(n)
    if hits.empty:
        print("No enriched variants to plot; skipping the bar chart.")
        return

    fig, ax = plt.subplots(figsize=(7, max(3, 0.32 * len(hits))))
    y = range(len(hits))

    ax.barh(y, hits["PJL"], height=0.6, color="#c5221f", label="PJL")
    ax.barh(y, hits["eur_mean"], height=0.3, color="#5f6368", label="European mean")

    ax.set_yticks(list(y))
    ax.set_yticklabels(hits["rsid"], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Risk allele frequency")
    ax.set_title("Risk alleles enriched in the Punjabi population")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", default="results/ranked_variants.csv")
    parser.add_argument("--outdir", default="figures")
    args = parser.parse_args()

    df = pd.read_csv(args.ranked)
    scatter_pjl_vs_european(df, f"{args.outdir}/pjl_vs_european.png")
    bar_top_variants(df, f"{args.outdir}/top_variants.png")
    print(f"Figures written to {args.outdir}/")


if __name__ == "__main__":
    main()
