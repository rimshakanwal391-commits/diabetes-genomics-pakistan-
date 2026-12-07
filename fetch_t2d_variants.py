"""
Step 1. Collect type 2 diabetes risk variants from the GWAS Catalog.

Input:  none (queries the GWAS Catalog REST API)
Output: data/t2d_variants.csv  with columns
        rsid, chromosome, position, risk_allele, p_value, odds_ratio, pubmed_id

Trait: type II diabetes mellitus, EFO_0001360.
"""

import argparse
import time

import pandas as pd
import requests

GWAS_API = "https://www.ebi.ac.uk/gwas/rest/api"
T2D_EFO = "EFO_0001360"


def fetch_associations(efo_id: str, p_max: float, page_size: int = 500) -> list[dict]:
    """Page through every association the GWAS Catalog holds for one trait."""
    rows, page = [], 0
    while True:
        resp = requests.get(
            f"{GWAS_API}/efoTraits/{efo_id}/associations",
            params={"page": page, "size": page_size, "projection": "associationByEfoTrait"},
            headers={"Accept": "application/json"},
            timeout=60,
        )
        resp.raise_for_status()
        payload = resp.json()
        batch = payload.get("_embedded", {}).get("associations", [])
        if not batch:
            break

        for assoc in batch:
            p_value = assoc.get("pvalue")
            if p_value is None or p_value > p_max:
                continue
            for locus in assoc.get("loci", []):
                for allele in locus.get("strongestRiskAlleles", []):
                    name = allele.get("riskAlleleName", "")
                    if "-" not in name:
                        continue
                    rsid, risk_allele = name.split("-", 1)
                    rows.append(
                        {
                            "rsid": rsid.strip(),
                            "risk_allele": risk_allele.strip(),
                            "p_value": p_value,
                            "odds_ratio": assoc.get("orPerCopyNum"),
                        }
                    )

        page += 1
        if page >= payload.get("page", {}).get("totalPages", 0):
            break
        time.sleep(0.2)  # be polite to the API

    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p-max", type=float, default=5e-8,
                        help="genome-wide significance threshold (default 5e-8)")
    parser.add_argument("--out", default="data/t2d_variants.csv")
    args = parser.parse_args()

    rows = fetch_associations(T2D_EFO, args.p_max)
    df = pd.DataFrame(rows)

    # One row per variant: keep the most significant association for each rsID.
    df = (
        df.sort_values("p_value")
        .drop_duplicates(subset="rsid", keep="first")
        .reset_index(drop=True)
    )

    df.to_csv(args.out, index=False)
    print(f"{len(df)} unique variants written to {args.out}")


if __name__ == "__main__":
    main()
