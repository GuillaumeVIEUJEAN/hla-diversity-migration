#!/usr/bin/env python3
"""
Step 7 - The animated map

    python3 07_animated_map.py

Input:   data/diversity_with_distance.csv   (step 4)
Outputs: output/animated_map.mp4
        output/animated_map_last_frame.png

Extra dependencies: cartopy and ffmpeg.
    conda install -c conda-forge cartopy ffmpeg
    (or  pip install cartopy  and  brew install ffmpeg  on macOS)

One locus only, HLA-DRB1
------------------------
Averaging diversity across the four loci would be wrong: 149 of 363
populations are typed at a single locus, and the loci sit at different
baselines. The average would mix "this population is not very diverse" with
"this population was only typed at HLA-B". DRB1 is used because it has the most
studies, 272.

Mercator
--------
Equal Earth and plate carree left wide empty bands above and below the frame.
Mercator, windowed between 64 S and 80 N, fills the panel and makes the map
about 40 % larger. The price is the stretching of high latitudes, which is
stated under the map: the distances shown are geodesics, not lengths measured
on screen.

The reveal order is a DISTANCE, not a time. That is the most likely
misreading of this animation, which is why it is said on screen.
"""

# ---- 0. Packages ------------------------------------------------------------
# cartopy draws the map and its projection, matplotlib animates, ffmpeg
# encodes.
import time

import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as manim
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from pyproj import Geod

import cartopy.crs as ccrs
import cartopy.feature as cfeature

from paths import DATA_DIR, OUTPUT_DIR
from references import COORD, ORIGIN, WAYPOINTS

# ---- 1. Parameters ----------------------------------------------------------
# Frame rate, duration, projection, colours, and the layout of every panel.
GEOD = Geod(ellps="WGS84")
LOCUS = "DRB1"
INK, META, ACCENT = "#1A1A1A", "#6B6B6B", "#C2185B"
FPS, SECONDS = 24, 20
EXTENT = [-179.9, 179.9, -64, 80]      # lon min, lon max, lat min, lat max
STEP_KM = 100.0                        # sampling step along a drawn route

# Routes as DRAWN. They extend each route to the far end of its region so the
# line reads. They are for the picture only: the populations' distances come
# from 04_migration_distance.py, never from here.
BRANCHES = {
    "Europe":   [ORIGIN, WAYPOINTS["Cairo"], WAYPOINTS["Istanbul"], (56.0, 22.0)],
    "Asia":     [ORIGIN, WAYPOINTS["Cairo"], (36.0, 110.0)],
    "Oceania":  [ORIGIN, WAYPOINTS["Cairo"], WAYPOINTS["Phnom Penh"], (-25.0, 134.0)],
    "Americas": [ORIGIN, WAYPOINTS["Cairo"], WAYPOINTS["Balkhash"], WAYPOINTS["Baikal"],
                WAYPOINTS["Anadyr"], WAYPOINTS["Prince Rupert"], (-38.0, -64.0)],
}
END_LABELS = {"Europe": (56.0, 22.0, "Europe"), "Asia": (36.0, 110.0, "East Asia"),
            "Oceania": (-25.0, 134.0, "Oceania"), "Americas": (-30.0, -82.0, "Americas")}

FOOTNOTE = (
    "The ribbon is the diversity the regression predicts at that distance, on the same scale as the dots.\n"
    "Populations appear in order of distance travelled, not in time. All are present-day; no ancient DNA.\n"
    "Mercator, so land far from the equator looks larger than it is; distances are great-circle."
)


# ---- 2. Sample a drawn route ------------------------------------------------
# Cuts a route into evenly spaced points, so the line can grow smoothly.
def sample_track(points, step_km=STEP_KM):
    """Sample a chain of geodesics and return lon, lat and cumulative km."""
    lons, lats, cumulative = [points[0][1]], [points[0][0]], [0.0]
    for (lat1, lon1), (lat2, lon2) in zip(points[:-1], points[1:]):
        leg_km = GEOD.inv(lon1, lat1, lon2, lat2)[2] / 1000.0
        n = max(int(leg_km / step_km), 1)
        for lon, lat in GEOD.npts(lon1, lat1, lon2, lat2, n) + [(lon2, lat2)]:
            step = GEOD.inv(lons[-1], lats[-1], lon, lat)[2] / 1000.0
            cumulative.append(cumulative[-1] + step)
            lons.append(lon)
            lats.append(lat)
    return np.array(lons), np.array(lats), np.array(cumulative)


# ---- 3. Main ----------------------------------------------------------------
# Loads the data, builds the scene once, then draws and encodes the frames.
def main():
    data = pd.read_csv(DATA_DIR / "diversity_with_distance.csv")
    data = data[data.locus == LOCUS].copy()
    data["lat"] = data.countryCode.map(lambda c: COORD[c][0])
    data["lon"] = data.countryCode.map(lambda c: COORD[c][1])
    data = data.sort_values("dist_km").reset_index(drop=True)

    model = sm.OLS(data.He, sm.add_constant(data.dist_km / 1000.0)).fit()
    max_distance = data.dist_km.max()
    print(f"n {len(data)}  max {max_distance:.0f} km  "
        f"slope {model.params.iloc[1]:.5f}  p {model.pvalues.iloc[1]:.0e}")

    tracks = {name: sample_track(points) for name, points in BRANCHES.items()}
    norm = Normalize(vmin=data.He.quantile(0.03), vmax=data.He.quantile(0.97))
    cmap = plt.get_cmap("viridis")

    n_frames = FPS * SECONDS
    hold_in, hold_out = int(1.2 * FPS), int(3.0 * FPS)

    def progress(i):
        if i < hold_in:
            return 0.0
        if i >= n_frames - hold_out:
            return 1.0
        return (i - hold_in) / (n_frames - hold_out - hold_in)

    # ---- 4. The static scene ------------------------------------------------
    # Everything that never moves: coastlines, graticule, the scatter
    # plot, the legend.
    fig = plt.figure(figsize=(12.8, 7.2), dpi=150)
    fig.patch.set_facecolor("white")
    ax_map = fig.add_axes([0.005, 0.165, 0.655, 0.725],
                        projection=ccrs.Mercator(central_longitude=150))
    ax_scatter = fig.add_axes([0.715, 0.21, 0.265, 0.53])
    cax = fig.add_axes([0.048, 0.228, 0.25, 0.015])  # the key fits in the South Atlantic
    ax_map.set_extent(EXTENT, crs=ccrs.PlateCarree())
    ax_map.add_feature(cfeature.NaturalEarthFeature("physical", "ocean", "110m"),
                    facecolor="#EEF2F5")
    ax_map.add_feature(cfeature.NaturalEarthFeature("physical", "land", "110m"),
                    facecolor="#E3DED4", edgecolor="#C9C2B4", linewidth=0.3)
    ax_map.spines["geo"].set_visible(False)

    # The ribbon is coloured by the diversity PREDICTED at that distance, on
    # the same scale as the dots, so the fitted trend and the observations are
    # read against each other with no second scale to learn.
    precomputed = {}
    for name, (lon, lat, cumulative) in tracks.items():
        points = np.column_stack([lon, lat])
        segments = np.stack([points[:-1], points[1:]], axis=1)
        # A segment that straddles the antimeridian would span the whole map.
        keep = np.abs(np.diff(lon)) < 180
        midpoint = (cumulative[:-1] + cumulative[1:]) / 2
        colours = cmap(norm(model.params.iloc[0]
                            + model.params.iloc[1] * (midpoint / 1000.0)))
        precomputed[name] = (segments, colours, midpoint, keep)

    ribbons = {name: ax_map.add_collection(
                LineCollection([], linewidths=5.0, transform=ccrs.PlateCarree(),
                                zorder=3, capstyle="round"))
            for name in tracks}
    heads = {name: ax_map.plot([], [], marker="o", ms=9, color="white", mec=ACCENT,
                            mew=2.2, transform=ccrs.PlateCarree(), zorder=11)[0]
            for name in tracks}
    labels = {}
    for name, (lat, lon, text) in END_LABELS.items():
        labels[name] = ax_map.text(
            lon, lat, "", transform=ccrs.PlateCarree(), fontsize=13, color="#4A4A4A",
            ha="right" if name == "Americas" else "center",
            va="center" if name == "Americas" else "bottom", zorder=12,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))

    # Distance marks every 5 000 km, skipped where they would overlap.
    placed = []
    for mark in range(5000, 30000, 5000):
        for name, (lon, lat, cumulative) in tracks.items():
            if cumulative[-1] < mark:
                continue
            j = int(np.searchsorted(cumulative, mark))
            point = (lon[j], lat[j])
            if any(abs(point[0] - q[0]) < 14 and abs(point[1] - q[1]) < 11 for q in placed):
                continue
            placed.append(point)
            ax_map.annotate(f"{mark // 1000}", xy=point,
                            xycoords=ccrs.PlateCarree()._as_mpl_transform(ax_map),
                            xytext=(0, -16), textcoords="offset points",
                            ha="center", va="top", fontsize=11.5, color="#4A4A4A", zorder=9,
                            bbox=dict(boxstyle="round,pad=0.12", fc="white",
                                    ec="none", alpha=0.85))
            ax_map.plot(*point, marker="o", ms=4.5, color="white", mec="#4A4A4A",
                        mew=1.2, transform=ccrs.PlateCarree(), zorder=9)

    ax_map.plot(ORIGIN[1], ORIGIN[0], marker="*", ms=19, color=ACCENT,
                mec="white", mew=0.8, transform=ccrs.PlateCarree(), zorder=10)
    ax_map.annotate("Addis Ababa", xy=(ORIGIN[1], ORIGIN[0]),
                    xycoords=ccrs.PlateCarree()._as_mpl_transform(ax_map),
                    xytext=(-10, -4), textcoords="offset points", ha="right",
                    va="center", fontsize=12.5, color=ACCENT, zorder=12,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))

    # facecolors="none" at creation, and above all NO c=. A scatter created
    # with c= stays in "mapped" mode and silently ignores set_facecolors
    # afterwards: the dots stay white for the whole animation, with no error.
    map_points = ax_map.scatter(np.empty(0), np.empty(0), s=62, facecolors="none",
                                edgecolors="white", linewidths=0.6, alpha=0.95,
                                transform=ccrs.PlateCarree(), zorder=6)

    fig.text(0.333, 0.145, FOOTNOTE, ha="center", va="top",
            fontsize=11.5, color=META, linespacing=1.5)

    colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                            orientation="horizontal")
    colorbar.set_label(f"HLA-{LOCUS} gene diversity", fontsize=12.5, color=INK)
    colorbar.outline.set_visible(False)
    cax.tick_params(labelsize=11, colors="#4A4A4A")
    colorbar.ax.xaxis.set_label_position("top")

    ax_scatter.set_xlim(-1.5, max_distance / 1000 + 1.5)
    ax_scatter.set_ylim(0.15, 1.0)
    ax_scatter.spines[["top", "right"]].set_visible(False)
    for spine in ax_scatter.spines.values():
        spine.set_color("#BBBBBB")
    ax_scatter.tick_params(labelsize=12, colors=META)
    ax_scatter.set_xlabel("Distance travelled (1 000 km)", fontsize=14, color=INK)
    ax_scatter.set_ylabel("Gene diversity", fontsize=14, color=INK)
    scatter_points = ax_scatter.scatter(np.empty(0), np.empty(0), s=30,
                                        facecolors="none", edgecolors="white",
                                        linewidths=0.3, alpha=0.9)
    fit_line, = ax_scatter.plot([], [], color=ACCENT, lw=3.0, zorder=6)
    stat_text = ax_scatter.text(0.97, 0.06, "", transform=ax_scatter.transAxes,
                                ha="right", va="bottom", fontsize=13, color=ACCENT)

    fig.text(0.015, 0.985, "Gene diversity falls with distance travelled out of Africa",
            fontsize=21, color=INK, va="top")
    # "population samples", not "populations": several samples can come from
    # one country, so these are not 272 distinct human groups.
    fig.text(0.015, 0.945,
            f"{len(data)} population samples, HLA-{LOCUS}, Allele Frequency Net Database",
            fontsize=13, color=META, va="top")
    counter = fig.text(0.975, 0.925, "", fontsize=18, color=INK,
                    ha="right", va="top", family="monospace")

    point_colours = cmap(norm(data.He.values))
    xy_map = np.column_stack([data.lon.values, data.lat.values])
    xy_scatter = np.column_stack([data.dist_km.values / 1000, data.He.values])
    distances = data.dist_km.values

    # ---- 5. One frame -------------------------------------------------------
    # What changes at frame i: how far each route has grown, and which
    # points have appeared.
    def draw(i):
        fraction = progress(i)
        threshold = fraction * max_distance
        for name, (lon, lat, cumulative) in tracks.items():
            segments, colours, midpoint, keep = precomputed[name]
            visible = keep & (midpoint <= threshold)
            ribbons[name].set_segments(segments[visible])
            ribbons[name].set_color(colours[visible])
            if threshold < min(cumulative[-1], max_distance * 0.995):
                j = int(np.searchsorted(cumulative, threshold))
                heads[name].set_data([lon[j]], [lat[j]])
                heads[name].set_visible(True)
                labels[name].set_text("")
            else:
                heads[name].set_visible(False)
                labels[name].set_text(END_LABELS[name][2])

        shown = distances <= threshold
        fresh = shown & (distances > threshold - 0.06 * max_distance)
        map_points.set_offsets(xy_map[shown])
        map_points.set_sizes(np.where(fresh[shown], 150, 62))
        map_points.set_facecolors(point_colours[shown])
        scatter_points.set_offsets(xy_scatter[shown])
        scatter_points.set_sizes(np.full(shown.sum(), 30.0))
        scatter_points.set_facecolors(point_colours[shown])
        counter.set_text(f"{threshold:,.0f} km travelled".replace(",", " "))

        if fraction > 0.985:
            xs = np.linspace(0, max_distance / 1000, 40)
            fit_line.set_data(xs, model.params.iloc[0] + model.params.iloc[1] * xs)
            stat_text.set_text(f"{model.params.iloc[1]:+.4f} per 1 000 km\n"
                            f"n = {len(data)}  p = {model.pvalues.iloc[1]:.0e}")
        return []

    # ---- 6. Render ----------------------------------------------------------
    # Hands the finished frames to ffmpeg.
    video_path = OUTPUT_DIR / "animated_map.mp4"
    started = time.time()
    manim.FuncAnimation(fig, draw, frames=n_frames, blit=False).save(
        str(video_path),
        writer=manim.FFMpegWriter(
            fps=FPS, bitrate=4200,
            metadata={"title": "Gene diversity falls with distance travelled out of Africa"}))
    print(f"{n_frames} frames in {time.time() - started:.0f} s")

    draw(n_frames - 1)
    fig.savefig(OUTPUT_DIR / "animated_map_last_frame.png", dpi=150)
    plt.close(fig)
    print(f"Written: output/animated_map.mp4 "
        f"({video_path.stat().st_size / 1e6:.1f} MB), "
        f"output/animated_map_last_frame.png")


if __name__ == "__main__":
    main()
