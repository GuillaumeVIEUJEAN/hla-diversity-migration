#!/usr/bin/env python3
"""
Step 2 - Clean the raw download

    python3 02_clean.py

Input:   data/afnd_all.csv              (step 1)
Outputs: data/alleles_clean.csv         one row per kept allele per study
        output/qc_log.csv              the count at every step, auditable

This is where the validity of everything downstream is decided. The dataset has
three traps, each documented below at the point where it is handled.
"""

# ---- 0. Packages ------------------------------------------------------------
# pandas does the grouping and filtering; references.py holds the decisions.
import sys

import pandas as pd

from paths import DATA_DIR, OUTPUT_DIR
from references import (COORD, INDIGENOUS_ETHNICITIES, NAMED_EXCLUSIONS,
                        MIN_SAMPLE_SIZE, FREQUENCY_SUM, MIN_FIELDS)


# ---- 1. HLA nomenclature helpers --------------------------------------------
# Two small tools for reading allele names: how detailed a name is, and
# how to shorten it.
def field_count(allele):
    """A*02:01:01 -> 3.

    HLA nomenclature separates fields with colons. Field 1 is the allele group,
    field 2 a different protein, fields 3 and 4 silent differences. Two studies
    that report different numbers of fields are not describing the same thing,
    which is what the whole of section 4 below is about.
    """
    allele = str(allele)
    if "*" not in allele:
        return 0
    return allele.split("*", 1)[1].count(":") + 1


def truncate(allele, k):
    """A*02:01:01 truncated to 2 fields -> A*02:01"""
    head, _, tail = str(allele).partition("*")
    return head + "*" + ":".join(tail.split(":")[:k])


# ---- 2. Main ----------------------------------------------------------------
# The cleaning, in five passes. Each one prints how many studies are left.
def main():
    log = []

    def record(step, value):
        log.append({"step": step, "value": value})
        print(f"{value:>8}  {step}")

    raw = pd.read_csv(DATA_DIR / "afnd_all.csv")
    record("rows downloaded", len(raw))

    # ---- 3. Trap 1: 38.7 % of rows have a frequency of zero -----------------
    # Pass 1: drop the alleles a study looked for and did not find.
    #
    # A frequency of 0 means "absent from this population", not "present at low
    # frequency". This runs before the resolution filter: a zero-frequency row
    # typed at one field would drag a study's minimum down and get the study
    # discarded. See README.md.
    rows = raw[raw.geneFrequency > 0].copy()
    record("rows at non-zero frequency", len(rows))
    record("studies (population x locus)", len(rows.groupby(["locus", "populationId"])))

    # ---- 4. Internal consistency and sample size ----------------------------
    # Pass 2: keep studies whose frequencies add up to about 1, with 50
    # people or more.
    #
    # Not summing to 1 means incomplete typing or missing alleles. The window
    # allows published rounding and little else.
    per_study = rows.groupby(["locus", "populationId"], as_index=False).agg(
        frequency_sum=("geneFrequency", "sum"),
        sample_size=("sampleSize", "max"),
        min_fields=("allele", lambda s: min(field_count(a) for a in s)),
    )
    kept = per_study[per_study.frequency_sum.between(*FREQUENCY_SUM)
                    & (per_study.sample_size >= MIN_SAMPLE_SIZE)]
    record(f"studies with sum in {FREQUENCY_SUM} and n >= {MIN_SAMPLE_SIZE}", len(kept))

    # ---- 5. Trap 2: the same allele at several resolutions ------------------
    # Pass 3: make allele names comparable inside each study, then merge
    # the duplicates.
    #
    # One study can contain both A*01:01 and A*01:01:01, the same allele at two
    # levels of detail; counting them separately inflates diversity.
    # Within EACH study, truncate to the field count of its least detailed
    # entry and sum the alleles that become identical. Studies whose minimum is
    # one field (A*01) are dropped: too coarse to measure diversity.
    kept = kept[kept.min_fields >= MIN_FIELDS]
    record(f"studies usable at {MIN_FIELDS} fields or more", len(kept))

    rows = rows.merge(kept[["locus", "populationId", "min_fields"]],
                    on=["locus", "populationId"])
    rows["allele_harmonised"] = [truncate(a, k)
                                for a, k in zip(rows.allele, rows.min_fields)]
    clean = (rows.groupby(["locus", "populationId", "population", "countryCode",
                        "ethnicity", "populationStandard", "allele_harmonised"],
                        as_index=False)
                .agg(frequency=("geneFrequency", "sum"),
                    sample_size=("sampleSize", "max")))

    # ---- 6. Trap 3: the diaspora --------------------------------------------
    # Pass 4: drop studies sampled far from where their ancestors lived.
    # See the comment on INDIGENOUS_ETHNICITIES in references.py.
    clean["region"] = clean.countryCode.map(
        lambda c: COORD[c][2] if c in COORD else None)
    unknown = sorted(set(clean.countryCode[clean.region.isna()]))
    if unknown:
        print(f"  WARNING: country codes missing from COORD: {unknown}", file=sys.stderr)

    in_place = [eth in INDIGENOUS_ETHNICITIES.get(region, [])
                for region, eth in zip(clean.region, clean.ethnicity)]
    clean = clean[in_place]
    record("studies after diaspora filter",
        len(clean.groupby(["locus", "populationId"])))

    # ---- 7. Named exclusions ------------------------------------------------
    # Pass 5: drop two studies by name, each for a reason given in
    # references.py.
    for name, loci in NAMED_EXCLUSIONS.items():
        clean = clean[~(clean.population.eq(name) & clean.locus.isin(loci))]
    record("studies after named exclusions",
        len(clean.groupby(["locus", "populationId"])))

    clean.to_csv(DATA_DIR / "alleles_clean.csv", index=False)
    pd.DataFrame(log).to_csv(OUTPUT_DIR / "qc_log.csv", index=False)
    print("\nWritten: data/alleles_clean.csv, output/qc_log.csv")


if __name__ == "__main__":
    main()
