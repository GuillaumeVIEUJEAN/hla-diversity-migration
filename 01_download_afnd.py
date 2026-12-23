#!/usr/bin/env python3
"""
Step 1 - Download HLA allele frequencies from AFND

Pulls the Allele Frequency Net Database through its JSON API.

    python3 01_download_afnd.py

Output: data/afnd_A.csv, afnd_B.csv, afnd_C.csv, afnd_DRB1.csv, and
        data/afnd_all.csv, about 108 000 rows in total.

Before scraping HTML, always check whether a site has an API. AFND's is
documented nowhere but works perfectly, returns structured JSON with every
column, and is far faster than the HLAfreq package, which requests 50 rows at a
time and drops columns on the way.

Cite as: Gonzalez-Galarza FF et al. Allele frequency net database (AFND) 2020
update. Nucleic Acids Research 2020, 48:D783-D788.
"""

# ---- 0. Packages ------------------------------------------------------------
# requests talks to the API, pandas holds the table, time paces the calls.
import sys
import time

import pandas as pd
import requests

from paths import DATA_DIR

# ---- 1. Parameters ----------------------------------------------------------
# Everything you might want to change: the API address, the loci, the
# page size.
BASE_URL = "https://www.allelefrequencies.net/api/hla/allele-frequencies/search"
LOCI = ["A", "B", "C", "DRB1"]       # the four classical loci with most data

# Bronze is largely old low-resolution serological typing, dropped at the
# source because resolution never measured cannot be recovered. Every other
# filter is applied later, where it can be changed without re-downloading.
POPULATION_STANDARD = "goldAndSilver"

PAGE_SIZE = 500                      # the API's hard maximum; 50 is the default
PAUSE_SECONDS = 0.5                  # a free academic service, not a target


# ---- 2. One locus at a time -------------------------------------------------
# Asks the API for one locus and keeps asking, page by page, until it
# has every row.
def download_locus(locus):
    """Fetch every page for one locus and return a DataFrame."""
    rows = []
    page = 1
    announced_total = None

    while True:
        response = requests.get(
            BASE_URL,
            params={"locus": locus,
                    "populationStandard": POPULATION_STANDARD,
                    "size": PAGE_SIZE,
                    "currentPage": page},
            timeout=120,
        )
        # Without this, an HTML error page would be stored as if it were data.
        response.raise_for_status()
        payload = response.json()

        if announced_total is None:
            announced_total = payload.get("totalElements")

        # Depending on the version the list sits under "content" or "data".
        batch = payload.get("content")
        if batch is None:
            batch = payload.get("data", [])
        if not batch:
            break

        rows.extend(batch)
        print(f"  [{locus}] page {page}, {len(batch)} rows, running total {len(rows)}",
            flush=True)
        page += 1
        time.sleep(PAUSE_SECONDS)

    frame = pd.DataFrame(rows)
    frame["locus"] = locus

    # Compared at the end as an integrity check, deliberately not used as the
    # loop's stop condition.
    if announced_total is not None and len(frame) != announced_total:
        print(f"  [{locus}] WARNING: received {len(frame)} rows, "
            f"API announced {announced_total}", file=sys.stderr)

    return frame


# ---- 3. All loci, then one combined file ------------------------------------
# Does that for the four loci, then writes them into a single CSV.
def main():
    frames = []
    for locus in LOCI:
        print(f"[{locus}] downloading...", flush=True)
        started = time.time()
        frame = download_locus(locus)
        print(f"[{locus}] {len(frame)} rows in {time.time() - started:.0f} s", flush=True)
        frame.to_csv(DATA_DIR / f"afnd_{locus}.csv", index=False)
        frames.append(frame)

    everything = pd.concat(frames, ignore_index=True)
    everything.to_csv(DATA_DIR / "afnd_all.csv", index=False)

    print(f"\nDone. {len(everything)} rows in data/afnd_all.csv")
    print("Columns:", list(everything.columns))
    print()
    print(everything.groupby("locus")
                    .agg(rows=("allele", "size"), populations=("population", "nunique"))
                    .to_string())


if __name__ == "__main__":
    main()
