"""
Step 2. Get 1000 Genomes allele frequencies for each variant, by population.

Input:  data/t2d_variants.csv   (from fetch_t2d_variants.py)
Output: data/allele_frequencies.csv  with one row per variant per population:
        rsid, population, allele, frequency

Populations used by default:
    PJL  Punjabi from Lahore, Pakistan      <- the population of interest
    GBR  British in England and Scotland
    CEU  Utah residents of European ancestry
    TSI  Tuscans in Italy
    YRI  Yoruba in Ibadan, Nigeria
    CHB  Han Chinese in Beijing
    GIH  Gujarati Indians in Houston        <- nearest South Asian comparison

Data source: Ensembl REST variation endpoint, which serves 1000 Genomes
phase 3 population frequencies. No VCF download needed.
"""

import argparse
import time

import pandas as pd
import requests

ENSEMBL = "https://rest.ensembl.org"

DEFAULT_POPULATIONS = ["PJL", "GBR", "CEU", "TSI", "YRI", "CHB", "GIH"]


def fetch_frequencies(rsid: str, populations: list[str]) -> list[dict]:
    """Return the 1000 Genomes phase 3 frequencies for one variant."""
    resp = requests.get(
        f"{ENSEMBL}/variation/human/{rsid}",
        params={"pops": 1},
        headers={"Content-Type": "application/json"},
        timeout=60,
    )
    if resp.status_code == 404:
        return []
    resp.raise_for_status()

    wanted = {f"1000GENOMES:phase_3:{p}": p for p in populations}
    rows = []
    for entry in resp.json().get("populations", []):
        label = entry.get("population")
        if label in wanted:
            rows.append(
                {
                    "rsid": rsid,
                    "population": wanted[label],
                    "allele": entry.get("allele"),
                    "frequency": entry.get("frequency"),
                }
            )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", default="data/t2d_variants.csv")
    parser.add_argument("--out", default="data/allele_frequencies.csv")
    parser.add_argument("--populations", nargs="+", default=DEFAULT_POPULATIONS)
    args = parser.parse_args()

    variants = pd.read_csv(args.variants)
    all_rows, missing = [], []

    for i, rsid in enumerate(variants["rsid"], start=1):
        try:
            rows = fetch_frequencies(rsid, args.populations)
        except requests.HTTPError as err:
            print(f"  skipped {rsid}: {err}")
            missing.append(rsid)
            continue

        if rows:
            all_rows.extend(rows)
        else:
            missing.append(rsid)

        if i % 25 == 0:
            print(f"  {i}/{len(variants)} variants done")
        time.sleep(0.1)  # Ensembl asks for no more than 15 requests a second

    pd.DataFrame(all_rows).to_csv(args.out, index=False)
    print(f"{len(all_rows)} frequency rows written to {args.out}")
    if missing:
        print(f"{len(missing)} variants had no 1000 Genomes entry, for example: {missing[:5]}")


if __name__ == "__main__":
    main()
