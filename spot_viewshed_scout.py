#!/usr/bin/env python3
"""
spot_viewshed_scout.py — City sized viewshed optimized discovery tool

Written by Chris Casper
Version: 2.0
Date: 2026.06.09

Use conus_scout over a large region.
Use viewshed_scout for states
Use spot_viewshed_scout for cities

Find the best-viewshed points within X km of a GPS coordinate. Companion to 
viewshed_scout.py, which MUST sit in the same directory. Saves having to copy
and paste code between all three.

--center accepts space- or comma-separated coords
Specifically designed so folks can just dump in Google Maps coords. 

See viewshed_scout for limits and requirements. 

Only the tiles needed for the search circle plus the analysis radius are
loaded. No shapely needed for this version.

Usage:
  python3 spot_viewshed_scout.py data/30m-US --center 40.0379 -76.3055 --search-km 25
  python3 spot_viewshed_scout.py data/30m-US --center "40.0379, -76.3055" \
          --search-km 40 --obs-height 15 --radius-km 80 --top 25

Output CSV columns: rank, lat, lon, dist_km (from center), elev_m, relief_m,
score_km2 (approx visible area within --radius-km).


"""

import argparse
import csv
import math
import os
import sys
import time
import numpy as np


try:
    from viewshed_scout import (load_dem, find_candidates, score_candidate,
                                build_water_mask, pixel_size_m, water_padded,
                                M_PER_DEG_LAT)
except ImportError:
    sys.exit("ERROR: spot_viewshed_scout.py requires viewshed_scout.py in the "
             "same directory.")
# Missing main program alert

def parse_center(tokens):
    """Accept '--center 40.03 -76.30' or '--center \"40.03, -76.30\"'."""
    parts = []
    for t in tokens:
        parts.extend(p for p in t.replace(",", " ").split() if p)
    if len(parts) != 2:
        sys.exit("--center needs two values: LAT LON "
                 "(e.g. --center 40.0379 -76.3055)")
    try:
        lat, lon = float(parts[0]), float(parts[1])
    except ValueError:
        sys.exit(f"--center values must be decimal degrees, got: {parts}")
    if not (-90.0 <= lat <= 90.0) or not (-180.0 <= lon <= 180.0):
        sys.exit("--center out of range (lat -90..90, lon -180..180)")
    return lat, lon


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dem", help="GeoTIFF/VRT DEM in EPSG:4326, OR a directory "
                               "of .sdf/.sdf.bz2 tiles")
    p.add_argument("--center", nargs="+", required=True, metavar="LAT LON",
                   help="search center in decimal degrees, e.g. 40.0379 -76.3055 "
                        "(west longitudes are NEGATIVE)")
    p.add_argument("--search-km", type=float, default=25.0,
                   help="find candidates within this distance of the center "
                        "(default 25)")
    p.add_argument("--out", default="spot_candidates.csv", help="output CSV path")
    p.add_argument("--name-prefix", default=None,
                   help="prefix for the site_name column, producing names "
                        "like <prefix>_r001 (default: the --out filename stem)")
    p.add_argument("--obs-height", type=float, default=10.0,
                   help="observer/antenna height above ground, m (default 10)")
    p.add_argument("--radius-km", type=float, default=80.0,
                   help="max viewshed analysis radius, km (default 80)")
    p.add_argument("--azimuths", type=int, default=120,
                   help="rays per candidate (default 120 = 3 deg)")
    p.add_argument("--step-m", type=float, default=90.0,
                   help="sample spacing along rays, m (default 90)")
    p.add_argument("--window-km", type=float, default=5.0,
                   help="stage-1 local-max window, km (default 5; use 1-2 for "
                        "small search areas)")
    p.add_argument("--min-relief", type=float, default=30.0,
                   help="stage-1 min relief above local mean, m (default 30; "
                        "lower it in gentle terrain)")
    p.add_argument("--max-candidates", type=int, default=4000,
                   help="cap on stage-1 candidates passed to scoring (default 4000)")
    p.add_argument("--top", type=int, default=25,
                   help="number of ranked points written/printed (default 25)")
    p.add_argument("--coarse", type=int, default=0,
                   help="stage-1 decimation factor (default 0 = auto ~90 m cells)")
    p.add_argument("--water", choices=["exclude", "include"], default="exclude",
                   help="'exclude' (default): visible ocean/lake area does "
                        "not count toward the score; 'include': old behavior")
    args = p.parse_args()

    lat0, lon0 = parse_center(args.center)
    if lon0 > 0:
        print(f"NOTE: longitude {lon0} is in the EASTERN hemisphere. For North "
              f"America you almost certainly want {-lon0}.", file=sys.stderr)

    # load enough terrain (HGT or SDF) for the search circle plus the analysis radius
    reach_km = args.search_km + args.radius_km
    dlat = reach_km / 111.32
    dlon = reach_km / (111.32 * math.cos(math.radians(lat0)))
    load_bounds = (lat0 - dlat, lon0 - dlon, lat0 + dlat, lon0 + dlon)

    z, transform = load_dem(args.dem, load_bounds)
    print(f"DEM: {z.shape[1]} x {z.shape[0]} cells, "
          f"elev {np.nanmin(z):.0f}–{np.nanmax(z):.0f} m")
    wmask = (build_water_mask(z, pixel_size_m(z, transform))
             if args.water == "exclude" else None)

    rows, cols, relief = find_candidates(
        z, transform, args.window_km * 1000.0, args.min_relief,
        args.max_candidates, args.coarse)
    if wmask is not None and len(rows):
        on_land = ~water_padded(wmask)[rows, cols]
        if (~on_land).any():
            print(f"Dropping {(~on_land).sum()} candidates on water")
        rows, cols, relief = rows[on_land], cols[on_land], relief[on_land]

    # keep candidates inside the search circle 
    # equirectangular distance - cheated with AI math beyond his point
    t = transform
    lats = t.f + t.e * (rows + 0.5)
    lons = t.c + t.a * (cols + 0.5)
    m_per_deg_lon = M_PER_DEG_LAT * math.cos(math.radians(lat0))
    dist_km = np.sqrt(((lats - lat0) * M_PER_DEG_LAT) ** 2 +
                      ((lons - lon0) * m_per_deg_lon) ** 2) / 1000.0
    keep = dist_km <= args.search_km
    print(f"Search circle: {keep.sum()} of {len(rows)} candidates within "
          f"{args.search_km:.0f} km of {lat0:.5f}, {lon0:.5f}")
    rows, cols, relief, dist_km = rows[keep], cols[keep], relief[keep], dist_km[keep]
    if len(rows) == 0:
        sys.exit("No candidates inside the search circle — try a larger "
                 "--search-km, a smaller --window-km, or a lower --min-relief.")

    radius_m = args.radius_km * 1000.0
    print(f"Scoring {len(rows)} candidates "
          f"({args.azimuths} az x {int(radius_m / args.step_m)} samples each)...")
    t0 = time.time()
    scores = np.empty(len(rows), dtype=np.float64)
    for i, (r, c) in enumerate(zip(rows, cols)):
        scores[i] = score_candidate(z, transform, int(r), int(c),
                                    args.obs_height, radius_m,
                                    args.azimuths, args.step_m, wmask)
        if (i + 1) % 250 == 0 or i + 1 == len(rows):
            rate = (i + 1) / (time.time() - t0)
            print(f"  {i+1}/{len(rows)}  ({rate:.0f}/s, "
                  f"eta {(len(rows)-i-1)/rate:.0f}s)", flush=True)

    order = np.argsort(scores)[::-1][:args.top]
    stem = os.path.splitext(os.path.basename(args.out))[0]
    prefix = args.name_prefix or "".join(
        c if (c.isalnum() or c in "._-") else "_" for c in stem
    ).strip("._-") or "spot"
    with open(args.out, "w", newline="") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(["rank", "site_name", "lat", "lon", "dist_km",
                       "elev_m", "relief_m", "score_km2"])
        for rank, i in enumerate(order, 1):
            r, c = int(rows[i]), int(cols[i])
            lat = t.f + t.e * (r + 0.5)
            lon = t.c + t.a * (c + 0.5)
            wcsv.writerow([rank, f"{prefix}_r{rank:03d}",
                           f"{lat:.5f}", f"{lon:.5f}",
                           f"{dist_km[i]:.1f}", f"{z[r, c]:.0f}",
                           f"{relief[i]:.0f}", f"{scores[i] / 1e6:.1f}"])

    print(f"\nWrote {min(args.top, len(order))} points to {args.out}\n")
    print(f"{'rank':>4} {'lat':>10} {'lon':>11} {'dist_km':>8} "
          f"{'elev_m':>7} {'score_km2':>10}")
    for rank, i in enumerate(order[:20], 1):
        r, c = int(rows[i]), int(cols[i])
        lat = t.f + t.e * (r + 0.5)
        lon = t.c + t.a * (c + 0.5)
        print(f"{rank:>4} {lat:>10.5f} {lon:>11.5f} {dist_km[i]:>8.1f} "
              f"{z[r, c]:>7.0f} {scores[i]/1e6:>10.1f}")


if __name__ == "__main__":
    main()
