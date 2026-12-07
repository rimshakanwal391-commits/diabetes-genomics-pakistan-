# Type 2 diabetes risk variants in the Punjabi population of Lahore

Most of what we know about the genetics of type 2 diabetes was discovered in
people of European ancestry. Pakistan has one of the highest rates of the
disease in the world. This project asks a narrow version of the gap that
follows: **which type 2 diabetes risk alleles are common in Punjabis and rare
in Europeans, and which of those are predicted to change gene regulation?**

Those are the variants that studies in European cohorts are least likely to
have described well, and so the ones most worth testing experimentally.

## What the pipeline does

1. **Collect variants.** Pull every genome-wide significant type 2 diabetes
   association from the GWAS Catalog (trait EFO_0001360).
2. **Get allele frequencies.** For each variant, read 1000 Genomes phase 3
   frequencies from Ensembl for PJL (Punjabi, Lahore) and for comparison
   populations: GBR, CEU, TSI (European), GIH (Gujarati), YRI, CHB.
3. **Score regulatory effect.** Score each variant with the AlphaGenome
   sequence model to predict how much it changes regulatory activity.
4. **Rank.** Combine the two, and flag variants whose risk allele is common in
   PJL and rare in Europeans.
5. **Plot.** Draw the frequency comparison and the shortlist.

## Running it

```bash
pip install -r requirements.txt

python src/fetch_t2d_variants.py          # -> data/t2d_variants.csv
python src/fetch_allele_frequencies.py    # -> data/allele_frequencies.csv

export ALPHAGENOME_API_KEY="your key"
python src/score_with_alphagenome.py      # -> results/alphagenome_scores.csv

python src/rank_variants.py               # -> results/ranked_variants.csv
python src/make_figures.py                # -> figures/*.png
```

Steps 1, 2, 4 and 5 run on their own. Step 3 needs an AlphaGenome API key.
If you skip step 3, step 4 still runs and ranks on frequency difference alone.

## Thresholds

The shortlist uses two working thresholds, which are choices and not
established definitions:

| Term | Working definition | Option |
|---|---|---|
| common in PJL | risk allele frequency ≥ 0.05 | `--pjl-min` |
| rare in Europeans | mean frequency across GBR, CEU, TSI < 0.01 | `--eur-max` |

Both can be changed on the command line, and the conclusions should be
checked against more than one setting.

## Layout

```
src/     the five pipeline steps, in order
data/    inputs and intermediate tables (not tracked)
results/ ranked output (not tracked)
figures/ plots (not tracked)
notebooks/ the exploratory Colab notebook
```

## Limits

This is a prediction, not a result. Every variant on the shortlist is a
hypothesis that something regulatory happens, in some cell type, at some time.
None of it is validated experimentally. The 1000 Genomes PJL panel is also
small, so a frequency estimate from it carries real uncertainty, and allele
frequency differences between populations arise for many reasons besides
disease biology.

## Data sources

- GWAS Catalog, EMBL-EBI — type 2 diabetes associations
- Ensembl REST API — 1000 Genomes phase 3 population frequencies
- AlphaGenome, Google DeepMind — regulatory effect prediction

## Author

Rimsha Kanwal, BS Bioinformatics, The University of Lahore.
