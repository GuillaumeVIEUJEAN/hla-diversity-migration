#!/usr/bin/env python3
"""
Step 6 - The four-panel figure

    python3 06_figure.py

Input:  data/diversity_with_distance.csv   (step 4)
Output: output/diversity_vs_distance.png

Presentation choices, and why
-----------------------------
One panel per locus rather than one plot with four colours: the four loci sit
at different baselines, and overlaid they would be four stacked clouds. Split
apart, the eye compares the SLOPES, which are the subject, not the heights,
which are not.

Axes are shared across panels (sharex, sharey). This matters: with free axes
matplotlib rescales each panel and four different slopes look identical.

Points are semi-transparent because they overlap heavily, especially around
9 000 km where East Asia is densely sampled. Without transparency the density
is invisible.
"""

# ---- 0. Packages ------------------------------------------------------------
# matplotlib draws; statsmodels and scipy recompute the numbers shown
# on the figure.
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import f as f_distribution

from paths import DATA_DIR, OUTPUT_DIR

# ---- 1. Parameters ----------------------------------------------------------
# Colours, sizes and fonts, all in one place.
LOCI = ["A", "B", "C", "DRB1"]
ACCENT, POINTS, GREY = "#C2185B", "#8C8C8C", "#6B6B6B"
FIGSIZE = (8, 7.2)
BASE_SIZE, SMALL_SIZE, TICK_SIZE = 15, 13, 12


def apply_style():
    plt.rcParams.update({
        "font.size": BASE_SIZE, "axes.labelsize": BASE_SIZE,
        "axes.titlesize": BASE_SIZE, "legend.fontsize": SMALL_SIZE,
        "xtick.labelsize": TICK_SIZE, "ytick.labelsize": TICK_SIZE,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


# ---- 2. The interaction test shown in the subtitle --------------------------
# Recomputed here so the subtitle cannot drift from the data.
def heterogeneity_test(data):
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
    return f_statistic, 1 - f_distribution.cdf(f_statistic, 3, model_interaction.df_resid)


# ---- 3. Draw ----------------------------------------------------------------
# Builds the four panels, one per locus: the points, the fitted line,
# the numbers.
def main():
    data = pd.read_csv(DATA_DIR / "diversity_with_distance.csv")
    apply_style()

    fits = {locus: sm.OLS(data[data.locus == locus].He,
                        sm.add_constant(data[data.locus == locus].dist_km / 1000.0)).fit()
            for locus in LOCI}
    f_statistic, p_value = heterogeneity_test(data)

    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE, sharex=True, sharey=True)
    for ax, locus in zip(axes.ravel(), LOCI):
        model, studies = fits[locus], data[data.locus == locus]
        ax.scatter(studies.dist_km / 1000, studies.He,
                s=14, c=POINTS, alpha=0.35, linewidths=0)
        xs = np.linspace((data.dist_km / 1000).min(), (data.dist_km / 1000).max(), 50)
        ax.plot(xs, model.params.iloc[0] + model.params.iloc[1] * xs,
                color=ACCENT, lw=2.4, zorder=5)
        ax.set_title(f"HLA-{locus}\n{model.params.iloc[1]:+.4f} per 1 000 km", loc="left")
        ax.text(0.03, 0.05, f"n = {int(model.nobs)}", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=SMALL_SIZE, color=GREY)
        ax.margins(0.04)

    fig.supxlabel("Migration distance from East Africa (1 000 km)", fontsize=BASE_SIZE)
    fig.supylabel("Gene diversity", fontsize=BASE_SIZE)
    fig.suptitle("HLA diversity falls along the out-of-Africa route at all four loci",
                x=0.015, ha="left", fontsize=BASE_SIZE)
    fig.text(0.015, 0.935,
            f"The four slopes do not differ significantly "
            f"(F = {f_statistic:.2f}, p = {p_value:.2f}, logit scale)",
            fontsize=TICK_SIZE, color=GREY, ha="left", va="top")
    fig.tight_layout(rect=[0.015, 0.015, 1, 0.925])

    # Gene diversity against migration distance, one panel per locus: 873 AFND
    # population studies that passed the quality control of step 2, distance by
    # the corrected route of step 4, diversity by Nei from raw frequencies.
    # Falls at every locus, -0.0098 per 1 000 km at HLA-A to -0.0046 at HLA-B.
    fig.savefig(OUTPUT_DIR / "diversity_vs_distance.png")
    plt.close(fig)
    print("Written: output/diversity_vs_distance.png")


if __name__ == "__main__":
    main()
