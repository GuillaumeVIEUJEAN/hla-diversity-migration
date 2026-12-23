# HLA diversity and the out-of-Africa migration

HLA gene diversity declines with migration distance from East Africa, at all
four classical loci, measured on public data from the Allele Frequency Net
Database.

![Gene diversity against migration distance](output/diversity_vs_distance.png)

## This is a replication, not a discovery

The finding was established twenty years ago and has been published at least
three times. Any claim of novelty here would be wrong.

- Prugnolle et al. 2005 showed it on HLA class I across 61 populations,
  concluding that human colonization history explains a substantial proportion
  of worldwide HLA diversity.
- Meyer et al. 2006 extended it to six classical loci, class II included,
  reporting lower heterozygosity and higher linkage disequilibrium at greater
  distances from Africa.
- Qutob et al. 2012 re-tested it on a global class I allotype database and
  recovered a clear decline at all three class I genes.

Qutob et al. also report a nuance that bears on the measure used here: with a
sequence-based measure of diversity in place of heterozygosity, the correlation
with distance from Africa disappears for HLA-C. This analysis uses the
frequency-based measure, the one for which the decline holds.

What this repository adds is scale (873 studies rather than 61 populations),
HLA-DRB1 on current data, a corrected migration route, an explicit null result
on whether the loci decline at different rates, and code anyone can run.

## Result

| Locus | Slope per 1 000 km | r² | n | p |
|---|---|---|---|---|
| HLA-A | −0.00983 | 0.212 | 213 | 1.4e-12 |
| HLA-B | −0.00463 | 0.232 | 211 | 1.2e-13 |
| HLA-C | −0.00766 | 0.351 | 177 | 3.5e-18 |
| HLA-DRB1 | −0.00664 | 0.230 | 272 | 4.7e-17 |

873 population studies, longest distance 27 833 km.

The four slopes do not differ significantly from one another
(F = 1.87, p = 0.13, interaction test on logit(He)). An earlier pass of this
analysis concluded that they did. That was a ceiling artefact of a statistic
bounded at 1, and it was retracted; the logit transformation removes the bound.

## What the result does and does not say

It says the demographic signal of the out-of-Africa expansion is readable in
HLA, genes under balancing selection that actively works to preserve their
diversity. The signal survives the pressure that ought to erase it.

It does not demonstrate the route. The distance axis is **built** from
Ramachandran et al.'s waypoints. We test agreement with a model assumed in
advance, not the model itself.

It does not say that all HLA alleles descend from African ones. This measures a
quantity of diversity, not a genealogy. Abi-Rached et al. 2011 showed the
opposite for some alleles, acquired outside Africa by admixture with archaic
populations.

The correlation with distance is consistent with a serial founder effect
without demonstrating one: a persistently smaller effective population size far
from Africa would produce the same slope.

## Robustness

The slope survives dropping Africa, the Americas, Oceania or East Asia, a
threshold of n ≥ 100, gold-quality studies only, and the control that matters
most.

That control is one study per country. Several studies from one country are not
independent observations: they share a gene pool, often share a laboratory, and
because coordinates are country centroids they share one distance exactly.
Taiwan alone contributes 71 studies stacked at 11 170 km, which ordinary least
squares treats as 71 independent pieces of evidence. Reducing each country to a
single median value leaves the slopes almost unchanged (−0.0074, −0.0041,
−0.0072, −0.0064) and **raises r² to 0.38, 0.38, 0.56 and 0.41**. Collapsing
removes within-country noise and leaves the between-country signal.

One subset does weaken the result: studies with n ≥ 500 give slopes of −0.0040
to −0.0014 at p between 0.016 and 0.057. That subset contains **no African
study at all**, is half European bone-marrow registries (103 of 210), and spans
only 2 854 to 19 043 km instead of 275 to 27 833. This is range restriction,
not a counter-result. It is printed by `05_regression.py` on every run.

## A comparison worth making

Ramachandran et al. reach r² = 0.76 by averaging 783 neutral microsatellites
per population. This analysis reaches 0.21 to 0.35 on single HLA loci, and 0.38
to 0.56 once each country is reduced to one study. The gap is expected: a
single locus under balancing selection, measured at country centroids across
studies of unequal size and method, cannot track demography as closely as a
genome-wide average.

## The pipeline

Run in order; each step reads the previous step's output.

| Script | Input | Output |
|---|---|---|
| `01_download_afnd.py` | AFND API | `data/afnd_all.csv` |
| `02_clean.py` | `afnd_all.csv` | `data/alleles_clean.csv`, `output/qc_log.csv` |
| `03_gene_diversity.py` | `alleles_clean.csv` | `data/gene_diversity.csv` |
| `04_migration_distance.py` | `gene_diversity.csv` | `data/diversity_with_distance.csv` |
| `05_regression.py` | `diversity_with_distance.csv` | `output/slopes.csv`, `output/robustness.csv` |
| `06_figure.py` | `diversity_with_distance.csv` | `output/diversity_vs_distance.png` |
| `07_animated_map.py` | `diversity_with_distance.csv` | `output/animated_map.mp4` |

`references.py` holds every choice: country coordinates, the diaspora filter,
named exclusions, waypoints, thresholds. Nothing arguable is buried in the
logic. `paths.py` holds the folder layout.

## Three traps in this dataset

Each is documented in `02_clean.py` at the point where it is handled.

1. **38.7 % of rows have a frequency of zero.** These are alleles that were
   looked for and not found, not rare alleles. Keeping them does not change the
   frequency sums or the diversity, since a zero adds nothing to the sum of `f`
   or of `f^2`; across all 1 860 study-locus pairs not one sum changes. What it
   does is inflate the allele count (median 32 per study instead of 24) and, in
   43 pairs, drag the study's minimum resolution down to one field, so the
   resolution filter then discards 37 otherwise valid studies. That is why this
   step runs first.
2. **The same allele appears at several resolutions** within one study
   (`A*01:01` and `A*01:01:01`). Everything is truncated to the least detailed
   entry of that study.
3. **The diaspora.** AFND samples where people live, not where their ancestors
   came from. "USA Caucasian" is European ancestry at American coordinates. The
   filter removes 321 of 1 198 studies, mostly European and Asian diasporas in
   the United States, Brazil and Australia.

## Nei's correction

Gene diversity is Nei's (1978) unbiased expected heterozygosity, which
multiplies the raw figure by `2n / (2n - 1)`. The correction is applied because
it is the right estimator, not because it helps the result: it is small, and it
works mildly against the decline.

It is +1.01 % at the 50-individual floor and +0.42 % at the median study. The
largest samples are European (median 1 028 individuals, so almost no
correction), the smallest are in Oceania (65) and South Asia (91), and Africa
sits in the middle (101) rather than at the bottom, so small studies fall at
both ends of the route. Removing the correction therefore makes every slope
marginally steeper, not flatter:

| Locus | With correction | Without |
| --- | --- | --- |
| HLA-A | -0.00983 | -0.00988 |
| HLA-B | -0.00463 | -0.00474 |
| HLA-C | -0.00766 | -0.00776 |
| HLA-DRB1 | -0.00664 | -0.00673 |

## Typing resolution

868 of the 873 studies end up at two fields and 5 at three. Adding resolution as
a covariate leaves every slope unchanged and its own effect is not significant
(p 0.43 to 0.67), so harmonising within each study is enough: studies typed more
deeply do not come out more diverse.

## The route, and a problem in the original

Ramachandran et al. correct great-circle distances by routing through five
obligatory waypoints, "taking into account the belief that until recently
humans did not generally cross large bodies of water while migrating". The
criterion is maritime: it constrains which places a route passes through, not
what the geodesic does between them.

Nothing in that scheme stops the Cairo-to-Anadyr leg from peaking at **77.6 °N**,
over the Arctic Ocean. The authors report one sensitivity test, on a southern
Red Sea waypoint, and state the results are not shown; no other waypoint set is
reported. The Arctic excursion is invisible in the paper because the route is
never drawn.

Adding Lake Balkhash and Lake Baikal brings the peak to 65.3 °N, across Siberia.
Every American study moves about 1 475 km and each slope flattens by roughly
10 %. The conclusion holds either way, so this is better read as an extra
robustness check than as a correction.

## Quality-control chain

```
108 034  rows downloaded
 66 178  rows at non-zero frequency
  1 860  studies (population x locus)
  1 514  frequency sum in [0.95, 1.05] and n >= 50
  1 198  usable at two fields or more
    877  after the diaspora filter
    873  after named exclusions
```

## Install

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# step 7 also needs ffmpeg: brew install ffmpeg
```

## Data

The raw AFND data are not redistributed here. `01_download_afnd.py` fetches
them from the official API.

## References

- Gonzalez-Galarza FF et al. Allele frequency net database (AFND) 2020 update.
  *Nucleic Acids Research* 2020, 48:D783-D788.
  https://doi.org/10.1093/nar/gkz1029
- Ramachandran S et al. Support from the relationship of genetic and geographic
  distance in human populations for a serial founder effect originating in
  Africa. *PNAS* 2005, 102:15942-15947.
  https://doi.org/10.1073/pnas.0507611102
- Nei M. Estimation of average heterozygosity and genetic distance from a small
  number of individuals. *Genetics* 1978, 89:583-590.
  https://doi.org/10.1093/genetics/89.3.583
- Prugnolle F et al. Pathogen-driven selection and worldwide HLA class I
  diversity. *Current Biology* 2005, 15:1022-1027.
  https://doi.org/10.1016/j.cub.2005.04.050
- Meyer D et al. Signatures of demographic history and natural selection in the
  human major histocompatibility complex loci. *Genetics* 2006, 173:2121-2142.
  https://doi.org/10.1534/genetics.105.052837
- Qutob N et al. Signatures of historical demography and pathogen richness on
  MHC class I genes. *Immunogenetics* 2012, 64:165-175.
  https://doi.org/10.1007/s00251-011-0576-y
- Abi-Rached L et al. The shaping of modern human immune systems by
  multiregional admixture with archaic humans. *Science* 2011, 334:89-94.
  https://doi.org/10.1126/science.1209202
