#!/usr/bin/env python3
"""
Step 5 - Regression, locus heterogeneity, and robustness

    python3 05_regression.py

Input:   data/diversity_with_distance.csv   (step 4)
Outputs: output/slopes.csv, output/robustness.csv

The main model is deliberately as simple as it can be: one straight line per
locus, diversity against distance. No mixed model, no covariates. A result that
only appears under a complicated model is a result you cannot defend in three
sentences.

The robustness checks are not a formality. They exist to try to break the
result. The one that does weaken it (n >= 500) is kept and explained, not
buried.
"""

# ---- 0. Packages ------------------------------------------------------------
# statsmodels fits the lines, scipy supplies the F distribution for the test.
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import f as f_distribution

from paths import DATA_DIR, OUTPUT_DIR

# ---- 1. Parameters ----------------------------------------------------------
# Which loci, and the subsets to re-test the result on.
LOCI = ["A", "B", "C", "DRB1"]
ALPHA = 0.01          # the threshold flagged in the robustness table
MIN_STUDIES = 10      # below this a subset is not fitted at all


# ---- 2. The main model ------------------------------------------------------
# Fits one straight line: diversity against distance, in thousands of km.
def fit(subset):
    """He ~ distance, with distance in thousands of km."""
    x = sm.add_constant(subset.dist_km / 1000.0)
    return sm.OLS(subset.He, x).fit()


# ---- 3. Do the four loci decline at different rates? ------------------------
# Compares a model that lets the four slopes differ with one that forces
# them equal.
def heterogeneity_test(data):
    """Nested F test of a locus-by-distance interaction.

    The test runs on logit(He), not on He. He is bounded at 1, and HLA-B sits
    closest to that bound, so on the raw scale its slope looks flatter simply
    because it has less room to fall. That is a ceiling effect, not biology.
    This analysis first concluded there was a difference between loci for
    exactly that reason, before the mistake was caught. The logit removes the
    bound.
    """
    work = data.copy()
    work["logit_He"] = np.log(work.He / (1 - work.He))
    work["km"] = work.dist_km / 1000.0

    common = pd.get_dummies(work.locus, drop_first=True).astype(float)
    common["km"] = work.km
    model_common = sm.OLS(work.logit_He, sm.add_constant(common)).fit()

    interaction = common.copy()
    for column in [c for c in common.columns if c != "km"]:
        interaction["km:" + column] = common[column] * work.km
    model_interaction = sm.OLS(work.logit_He, sm.add_constant(interaction)).fit()

    f_statistic = (((model_common.ssr - model_interaction.ssr) / 3)
                / (model_interaction.ssr / model_interaction.df_resid))
    p_value = 1 - f_distribution.cdf(f_statistic, 3, model_interaction.df_resid)
    return f_statistic, p_value


# ---- 4. Robustness subsets --------------------------------------------------
# Nine ways of asking the same question on part of the data.
#
# Each removes or constrains something that could by itself produce the slope.
SUBSETS = {
    "all":                   lambda t: t,
    "without Africa":        lambda t: t[t.region != "Africa"],
    "without the Americas":  lambda t: t[t.region != "America"],
    "without Oceania":       lambda t: t[t.region != "Oceania"],
    "without East Asia":     lambda t: t[t.region != "East Asia"],
    "n >= 100":              lambda t: t[t.sampleSize >= 100],
    "n >= 500":              lambda t: t[t.sampleSize >= 500],
    "gold quality only":     lambda t: t[t.populationStandard == "Gold"],
    # The most important control. Studies from one country share a gene pool
    # and, because coordinates are centroids, one exact distance: Taiwan stacks
    # 71 studies at 11 170 km, which OLS counts as 71 independent observations.
    # One median value per country removes that pseudo-replication.
    "one study per country": lambda t: (t.groupby(["locus", "countryCode"], as_index=False)
                                        .agg(He=("He", "median"),
                                            dist_km=("dist_km", "median"))),
}


# ---- 5. Main ----------------------------------------------------------------
# Runs the model on everything and on each subset, then writes the tables.
def main():
    data = pd.read_csv(DATA_DIR / "diversity_with_distance.csv")

    print("=== main model ===")
    slopes = []
    for locus in LOCI:
        model = fit(data[data.locus == locus])
        slopes.append({"locus": locus,
                    "slope_per_1000km": model.params.iloc[1],
                    "r_squared": model.rsquared,
                    "n": int(model.nobs),
                    "p": model.pvalues.iloc[1]})
        print(f"  HLA-{locus:4s} {model.params.iloc[1]:+.5f}   "
            f"r2 {model.rsquared:.3f}   n {int(model.nobs):3d}   "
            f"p {model.pvalues.iloc[1]:.1e}")
    pd.DataFrame(slopes).to_csv(OUTPUT_DIR / "slopes.csv", index=False)

    f_statistic, p_value = heterogeneity_test(data)
    print("\n=== locus heterogeneity, on logit(He) ===")
    verdict = "significant difference" if p_value < 0.05 else "NO significant difference"
    print(f"  F = {f_statistic:.2f}, p = {p_value:.3f}  ->  {verdict}")

    print("\n=== robustness, slope per 1 000 km ===")
    print(f"  {'subset':24s} " + "  ".join(f"HLA-{l:<6s}" for l in LOCI))
    table = []
    for name, select in SUBSETS.items():
        subset = select(data)
        cells, row = [], {"subset": name}
        for locus in LOCI:
            studies = subset[subset.locus == locus]
            if len(studies) < MIN_STUDIES:
                cells.append("     .   ")
                continue
            model = fit(studies)
            row[f"slope_{locus}"] = model.params.iloc[1]
            row[f"p_{locus}"] = model.pvalues.iloc[1]
            row[f"n_{locus}"] = int(model.nobs)
            flag = "" if model.pvalues.iloc[1] < ALPHA else " !"
            cells.append(f"{model.params.iloc[1]:+.4f}{flag:2s}")
        table.append(row)
        print(f"  {name:24s} " + "  ".join(f"{c:9s}" for c in cells))
    print(f"  ( ! = p >= {ALPHA} )")

    pd.DataFrame(table).to_csv(OUTPUT_DIR / "robustness.csv", index=False)
    print("\nWritten: output/slopes.csv, output/robustness.csv")


if __name__ == "__main__":
    main()
