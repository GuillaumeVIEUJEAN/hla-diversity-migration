#!/usr/bin/env python3
"""
Step 4 - Migration distance from East Africa

    python3 04_migration_distance.py

Input:  data/gene_diversity.csv            (step 3)
Output: data/diversity_with_distance.csv

Distance TRAVELLED, not straight-line distance: Chile is 13 000 km away as the
crow flies, but nobody crossed the Atlantic. Geodesic legs from Addis Ababa
through the region's obligatory waypoints (ROUTE in references.py) to the
population's country.
"""

# ---- 0. Packages ------------------------------------------------------------
# pyproj measures distances on the real, slightly flattened Earth.
import pandas as pd
from pyproj import Geod

from paths import DATA_DIR
from references import COORD, ORIGIN, WAYPOINTS, ROUTE

# ---- 1. Parameters ----------------------------------------------------------
# The Earth model, and how finely a route is sampled for the latitude check.
GEOD = Geod(ellps="WGS84")    # WGS84 ellipsoid, as used by GPS
SAMPLES_PER_LEG = 60          # for the maximum-latitude check only


# ---- 2. Distances -----------------------------------------------------------
# Three helpers: between two points, along a whole route, and how far
# north a route goes.
def geodesic_km(point_a, point_b):
    """Geodesic between two (latitude, longitude) points, in kilometres."""
    (lat1, lon1), (lat2, lon2) = point_a, point_b
    return GEOD.inv(lon1, lat1, lon2, lat2)[2] / 1000.0


def distance_travelled(region, destination):
    """Origin -> the region's waypoints -> destination, summed."""
    legs = [ORIGIN] + [WAYPOINTS[name] for name in ROUTE[region]] + [destination]
    return sum(geodesic_km(a, b) for a, b in zip(legs[:-1], legs[1:]))


def highest_latitude(region):
    """Northernmost point a region's route reaches. Prints every run: a geodesic
    bends poleward, and this is what caught Cairo-Anadyr crossing the Arctic."""
    legs = [ORIGIN] + [WAYPOINTS[name] for name in ROUTE[region]]
    if len(legs) < 2:
        return ORIGIN[0]
    peak = ORIGIN[0]
    for (lat1, lon1), (lat2, lon2) in zip(legs[:-1], legs[1:]):
        for _, lat in GEOD.npts(lon1, lat1, lon2, lat2, SAMPLES_PER_LEG):
            peak = max(peak, lat)
    return peak


# ---- 3. Main ----------------------------------------------------------------
# Gives every study its distance travelled, then prints the checks.
def main():
    diversity = pd.read_csv(DATA_DIR / "gene_diversity.csv")
    diversity["dist_km"] = [
        distance_travelled(region, (COORD[code][0], COORD[code][1]))
        for region, code in zip(diversity.region, diversity.countryCode)
    ]
    diversity.to_csv(DATA_DIR / "diversity_with_distance.csv", index=False)

    print("Highest latitude reached by each route:")
    for region in ROUTE:
        print(f"  {region:16s} {highest_latitude(region):5.1f} N")
    print(f"\nLongest distance in the dataset:  {diversity.dist_km.max():,.0f} km"
        .replace(",", " "))
    print(f"Shortest distance in the dataset: {diversity.dist_km.min():,.0f} km"
        .replace(",", " "))
    print("\nWritten: data/diversity_with_distance.csv")


if __name__ == "__main__":
    main()
