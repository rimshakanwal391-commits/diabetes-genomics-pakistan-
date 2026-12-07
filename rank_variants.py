"""
Step 4. Combine the frequency table with the AlphaGenome scores and rank variants.

Inputs:
    data/t2d_variants.csv          risk variants and their risk alleles
    data/allele_frequencies.csv    per-population frequencies
    results/alphagenome_scores.csv optional, columns: rsid, regulatory_score

Output:
    results/ranked_variants.csv

The variants of interest are those whose risk allele is common in the Punjabi
population of Lahore and rare in European populations, because studies carried
out in European cohorts are least likely to have described them well.

"Common in PJL" and "rare in Europeans" are our working thresholds, not
established definitions; both are command line options.
"""

import argparse

import pandas as pd

EUROPEAN = ["GBR", "CEU", "TSI"]


def build_matrix(freqs: pd.DataFrame, variants: pd.DataFrame) -> pd.DataFrame:
    """One row per variant, one column per population, holding risk allele frequency."""
    merged = freqs.merge(variants[["rsid", "risk_allele"]], on="rsid", how="inner")
    risk_only = merged[merged["allele"] == merged["risk_allele"]]
    wide = risk_only.pivot_table(
        index="rsid", columns="population", values="frequency", aggfunc="first"
    )
    return wide.reset_index()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", default="data/t2d_variants.csv")
    parser.add_argument("--frequencies", default="data/allele_frequencies.csv")
    parser.add_argument("--scores", default="results/alphagenome_scores.csv")
    parser.add_argument("--out", default="results/ranked_variants.csv")
    parser.add_argument("--pjl-min", type=float, default=0.05,
                        help="risk allele counts as common in PJL at or above this (default 0.05)")
    parser.add_argument("--eur-max", type=float, default=0.01,
                        help="risk allele counts as rare in Europeans below this (default 0.01)")
    args = parser.parse_args()

    variants = pd.read_csv(args.variants)
    freqs = pd.read_csv(args.frequencies)

    table = build_matrix(freqs, variants)

    present_eur = [p for p in EUROPEAN if p in table.columns]
    if "PJL" not in table.columns or not present_eur:
        raise SystemExit("Need PJL and at least one European population in the frequency table.")

    table["eur_mean"] = table[present_eur].mean(axis=1)
    table["pjl_minus_eur"] = table["PJL"] - table["eur_mean"]
    table["enriched_in_pjl"] = (
        (table["PJL"] >= args.pjl_min) & (table["eur_mean"] < args.eur_max)
    )

    # Attach the regulatory scores if the AlphaGenome step has been run.
    try:
        scores = pd.read_csv(args.scores)
        table = table.merge(scores[["rsid", "regulatory_score"]], on="rsid", how="left")
        sort_cols = ["enriched_in_pjl", "regulatory_score", "pjl_minus_eur"]
    except FileNotFoundError:
        print(f"No scores at {args.scores}; ranking on frequency difference alone.")
        sort_cols = ["enriched_in_pjl", "pjl_minus_eur"]

    table = table.sort_values(sort_cols, ascending=False).reset_index(drop=True)
    table = table.merge(variants[["rsid", "p_value", "odds_ratio"]], on="rsid", how="left")
    table.to_csv(args.out, index=False)

    n_hits = int(table["enriched_in_pjl"].sum())
    print(f"{len(table)} variants ranked, written to {args.out}")
    print(f"{n_hits} are common in PJL (>= {args.pjl_min}) and rare in Europeans (< {args.eur_max})")


if __name__ == "__main__":
    main()
