#!/usr/bin/env python3
"""
Step 3 - Nei's unbiased gene diversity

    python3 03_gene_diversity.py

Input:  data/alleles_clean.csv   (step 2)
Output: data/gene_diversity.csv  one row per study

    H = (2n / (2n - 1)) * (1 - sum(f_i^2))    n individuals, so 2n alleles

The correction is small here (+0.4 % at the median study) and makes the slopes
slightly flatter, not steeper: see "Nei's correction" in README.md.

Nei M, Genetics 1978, 89:583-90.
"""

# ---- 0. Packages ------------------------------------------------------------
# numpy for the arithmetic, pandas for the table.
import numpy as np
import pandas as pd

from paths import DATA_DIR


# ---- 1. The statistic -------------------------------------------------------
# Turns one study's allele frequencies into a single diversity number.
def nei_gene_diversity(frequencies, n_individuals):
    f = np.asarray(frequencies, dtype=float)
    n = 2 * n_individuals
    return (n / (n - 1)) * (1 - np.sum(f ** 2))


# ---- 2. One value per study -------------------------------------------------
# Applies it to every study and writes one row each.
def main():
    alleles = pd.read_csv(DATA_DIR / "alleles_clean.csv")

    records = []
    for (locus, population_id), study in alleles.groupby(["locus", "populationId"]):
        n = int(study.sample_size.max())
        records.append({
            "locus": locus,
            "populationId": population_id,
            "population": study.population.iloc[0],
            "countryCode": study.countryCode.iloc[0],
            "ethnicity": study.ethnicity.iloc[0],
            "region": study.region.iloc[0],
            "populationStandard": study.populationStandard.iloc[0],
            "sampleSize": n,
            "n_alleles": len(study),
            # Raw frequencies: rounding these to 3 decimals shifted He by
            # up to 8e-3 on the largest studies.
            "He": nei_gene_diversity(study.frequency.values, n),
        })

    diversity = pd.DataFrame(records)
    assert diversity.He.between(0, 1).all(), "gene diversity outside [0, 1]"
    diversity.to_csv(DATA_DIR / "gene_diversity.csv", index=False)

    print(f"{len(diversity)} studies")
    print(diversity.groupby("locus")
        .agg(studies=("He", "size"), median_He=("He", "median"))
        .round(3).to_string())
    print("\nWritten: data/gene_diversity.csv")


if __name__ == "__main__":
    main()
