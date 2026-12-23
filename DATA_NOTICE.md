# About `data/diversity_with_distance.csv`

This repository does **not** redistribute the Allele Frequency Net Database.
`01_download_afnd.py` fetches the raw data from AFND's own API.

What is included is one derived table: 873 rows, one per population study that
passed quality control, holding the study's identifiers, its sample size, the
number of alleles kept, the gene diversity recomputed here, and the migration
distance computed here. The allele frequencies themselves are not included.

It is included so that anyone can re-run steps 5 to 7, reproduce the figures
and check the statistics, without waiting on a download. If you use it, cite
the source of the underlying data:

> Gonzalez-Galarza FF, McCabe A, Santos EJMD, Jones J, Takeshita L,
> Ortega-Rivera ND, Cid-Pavon GMD, Ramsbottom K, Ghattaoraya G, Alfirevic A,
> Middleton D, Jones AR. Allele frequency net database (AFND) 2020 update:
> gold-standard data classification, open access genotype data and new query
> tools. *Nucleic Acids Research* 2020, 48(D1):D783-D788.
> https://doi.org/10.1093/nar/gkz1029

AFND does not state reuse terms for its data. This table is a recomputed
summary statistic rather than a copy of their records, but if AFND ask for it
to be removed, remove it; the pipeline still runs from step 1 without it.
