"""
Step 3. Score each variant for its predicted regulatory effect with AlphaGenome.

Input:  data/t2d_variants.csv
Output: results/alphagenome_scores.csv  with columns: rsid, regulatory_score

AlphaGenome needs an API key. Set it before running:

    export ALPHAGENOME_API_KEY="your key"

NOTE FOR RIMSHA
---------------
The scoring call lives in one place, score_one_variant() below. Paste the
working call from your Colab notebook into that function and nothing else in
this repository needs to change, because every other step only reads the two
columns rsid and regulatory_score.

Keep whatever score you used in Colab. What matters for the pipeline is that a
larger number means a larger predicted regulatory effect. If your score runs
the other way, flip the sign here rather than in rank_variants.py.
"""

import argparse
import os

import pandas as pd


def get_client():
    """Create the AlphaGenome client. Fill in from your Colab notebook."""
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        raise SystemExit("Set ALPHAGENOME_API_KEY before running this script.")

    from alphagenome.models import dna_client  # imported late so the rest runs without it

    return dna_client.create(api_key)


def score_one_variant(client, rsid: str, chromosome: str, position: int,
                      reference: str, alternate: str) -> float:
    """
    Return one number: how much this variant is predicted to change regulatory
    activity around it.

    Paste your Colab scoring code here. It should build the variant and the
    interval, call the model, and reduce the output to a single float.
    """
    raise NotImplementedError(
        "Paste the AlphaGenome scoring call from your Colab notebook here."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", default="data/t2d_variants.csv")
    parser.add_argument("--out", default="results/alphagenome_scores.csv")
    args = parser.parse_args()

    variants = pd.read_csv(args.variants)
    required = {"rsid", "chromosome", "position", "reference", "alternate"}
    missing = required - set(variants.columns)
    if missing:
        raise SystemExit(
            f"{args.variants} is missing these columns: {sorted(missing)}. "
            "Add genomic coordinates and alleles before scoring."
        )

    client = get_client()
    rows = []
    for i, v in enumerate(variants.itertuples(), start=1):
        try:
            score = score_one_variant(
                client, v.rsid, str(v.chromosome), int(v.position),
                str(v.reference), str(v.alternate),
            )
            rows.append({"rsid": v.rsid, "regulatory_score": score})
        except Exception as err:  # keep going; one bad variant should not stop the run
            print(f"  {v.rsid} failed: {err}")

        if i % 25 == 0:
            print(f"  {i}/{len(variants)} variants scored")

    pd.DataFrame(rows).to_csv(args.out, index=False)
    print(f"{len(rows)} scores written to {args.out}")


if __name__ == "__main__":
    main()
