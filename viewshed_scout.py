#!/usr/bin/env python3
"""
viewshed_scout.py — find the highest-viewshed candidate points across a state-scale DEM.

Written by Chris Casper
Version: 2.0
Date: 2026.06.09

Use conus_scout over a large region.
Use viewshed_scout for states
Use spot_viewshed_scout for cities

THIS IS THE MAIN CODE SECTION. 

Pipeline:
  Stage 1: local-maximum + relative-relief filter  -> candidate peaks/ridges
  Stage 2: radial approximate viewshed per candidate (horizon sweep along N azimuths,
           4/3-earth curvature for RF) -> approximate visible area in km^2
  Output : CSV of lat, lon, elevation, relief, score (visible km^2), sorted by score
  
The examination grid is 90m by 90m. Each cell in the DEM is viewed as potential candidate.
There's no gaps like a 1km by 1km point grid would work, some other programs do that.

A cell becomes a candidate if it's the best in a --window-km specified radius. Default 5km
It also has to clear --min-relief , eg minimum amount of height
Final coordinates are done in 30m. 

--step-m 90 is how finely the scoring rays are when computing visible viewshed for each point

Input terrain: either
  - a GeoTIFF/VRT mosaic in EPSG:4326 (from gdalbuildvrt on .hgt tiles), or
  - a DIRECTORY of SPLAT/signalserver .sdf or .sdf.bz2 tiles (the same
    directory you point signalserver's -sdf at). Auto-detected by path type.
Use the FULL uncropped terrain set (no cutline) so rays near the state border
see real neighboring terrain; pass --boundary to restrict candidates.


Dependencies:

sudo apt install gdal-bin wget
pip install numpy scipy shapely      
# OR 
# sudo apt install python3-numpy python3-scipy python3-shapely    

Generating GeoJSON boundary:

# Get state borders
wget https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_state_500k.zip
unzip cb_2024_us_state_500k.zip
# change state here
ogr2ogr -f GeoJSON -where "STUSPS = 'PA'" \
    pa_boundary.geojson \
    geojson/cb_2024_us_state_500k.shp
# List state
ogrinfo -ro -al -geom=NO pa_boundary.geojson | grep -E "Feature Count|NAME"



Generating GeoTIFF from VRT
# change HGT folder
gdalbuildvrt state.vrt /path/to/hgt/*.hgt
# Clip to state boundaries. Can get wonky. 
gdalwarp -cutline pa_boundary.geojson -crop_to_cutline \
         -dstnodata -32768 -co COMPRESS=LZW -co TILED=YES \
         state.vrt state_clip.tif
# Fill voids        
gdal_fillnodata.py -md 100 state.vrt full_dem.tif -co COMPRESS=LZW
# Sanity Test
gdalinfo -stats state_dem.tif 



Usage:


  python3 viewshed_scout.py /path/to/sdf_dir --boundary pa_boundary.geojson --out candidates.csv
  python3 viewshed_scout.py full_dem.tif --boundary pa_boundary.geojson \
          --obs-height 15 --radius-km 100 --top 50
  python3 viewshed_scout.py state_dem.tif --obs-height 15 --radius-km 80 --top 100 --out candidates.csv         
          
          


Notes:
  - Rays that leave the DEM edge stop accumulating area at the edge (conservative).
  - Score is an approximation of visible ground area within the radius, good for
    *ranking* sites. Run the winners through signalserver for real RF coverage.
"""

import argparse
import bz2
import csv
import glob
import math
import os
import re
import sys
import time

import numpy as np
from scipy import ndimage

R_EFF = 6371000.0 * (4.0 / 3.0)   # effective Earth radius (4/3-earth model for RF)
M_PER_DEG_LAT = 111320.0


class GeoTransform:
    """Minimal affine transform (only c, a, f, e are used by this script)."""
    def __init__(self, c, a, f, e):
        self.c, self.a, self.f, self.e = c, a, f, e


SDF_NAME = re.compile(r"^(-?\d+)[:_](-?\d+)[:_](-?\d+)[:_](-?\d+)(-hd)?\.sdf(\.bz2)?$")


def load_sdf_dir(path, load_bounds=None):
    """Mosaic a directory of SPLAT/signalserver .sdf (or .sdf.bz2) tiles.

    Format (verified against splat's srtm2sdf.c):
      filename  min_north:max_north:min_west:max_west[-hd].sdf  (deg WEST positive;
                signalserver also uses '_' separators on Windows filesystems)
      contents  4 header ints (max_west, min_north, min_west, max_north), then
                ippd*ippd elevations (ippd=1200, or 3600 for -hd), one per line,
                written south->north by row and east->west within each row,
                omitting the tile's north and east edges.

    load_bounds = (lat_min, lon_min, lat_max, lon_max): only tiles intersecting
    this box are loaded (essential for CONUS-wide tile sets).
    """
    files = sorted(glob.glob(os.path.join(path, "*.sdf")) +
                   glob.glob(os.path.join(path, "*.sdf.bz2")))
    tiles, ippd, skipped = [], None, 0
    for fp in files:
        m = SDF_NAME.match(os.path.basename(fp))
        if not m:
            continue
        min_n, max_n, min_w, max_w = (int(m.group(i)) for i in range(1, 5))
        tile_ippd = 3600 if m.group(5) else 1200
        if ippd is None:
            ippd = tile_ippd
        elif tile_ippd != ippd:
            sys.exit("ERROR: mixed standard and -hd SDF tiles in one directory.")
        if load_bounds is not None:
            la0, lo0, la1, lo1 = load_bounds
            if max_n <= la0 or min_n >= la1 or -min_w <= lo0 or -max_w >= lo1:
                skipped += 1
                continue
        tiles.append((fp, min_n, max_n, min_w, max_w))
    if not tiles:
        sys.exit(f"No matching .sdf tiles found in {path}"
                 + (" within the requested bounds." if load_bounds else "."))
    if skipped:
        print(f"SDF: skipping {skipped} tiles outside area of interest")

    est_gb = len(tiles) * ippd * ippd * 4 / 1e9
    if est_gb > 8.0:
        sys.exit(f"ERROR: selected {len(tiles)} tiles would need ~{est_gb:.0f} GB "
                 f"of RAM. Pass --boundary or --bbox to limit the area.")

    # mosaic extent (filename longitudes are west-positive -> signed degrees)
    lat_top = max(t[2] for t in tiles)
    lat_bot = min(t[1] for t in tiles)
    lon_left = min(-t[4] for t in tiles)
    lon_right = max(-t[3] for t in tiles)
    p = 1.0 / ippd
    H = (lat_top - lat_bot) * ippd
    W = (lon_right - lon_left) * ippd
    print(f"SDF mosaic: {len(tiles)} tiles, {W} x {H} cells "
          f"({ippd}/deg, ~{est_gb:.1f} GB), lon {lon_left}..{lon_right}, "
          f"lat {lat_bot}..{lat_top}")
    z = np.full((H, W), np.nan, dtype=np.float32)

    t0 = time.time()
    for i, (fp, min_n, max_n, min_w, max_w) in enumerate(tiles):
        if fp.endswith(".bz2"):
            with bz2.open(fp, "rt") as f:
                vals = np.array(f.read().split(), dtype=np.float32)
        else:
            vals = np.fromfile(fp, dtype=np.float32, sep="\n")
        if vals.size != 4 + ippd * ippd:
            sys.exit(f"ERROR: {fp} has {vals.size} values, "
                     f"expected {4 + ippd * ippd}")
        grid = vals[4:].reshape(ippd, ippd)        # rows S->N, cols E->W
        grid = grid[::-1, ::-1]                    # -> rows N->S, cols W->E
        r0 = (lat_top - max_n) * ippd
        c0 = (-max_w - lon_left) * ippd
        z[r0:r0 + ippd, c0:c0 + ippd] = grid
        if (i + 1) % 5 == 0 or i + 1 == len(tiles):
            print(f"  loaded {i+1}/{len(tiles)} tiles "
                  f"({(i+1)/(time.time()-t0):.1f}/s)", flush=True)

    # SDF samples sit on the SRTM grid; treating them as pixel centres of this
    # transform adds a fixed half-pixel (~45 m at 3-arcsec, ~15 m at 1-arcsec)
    # shift — negligible at the ray step sizes used here.
    return z, GeoTransform(c=lon_left, a=p, f=lat_top, e=-p)


def load_dem(path, load_bounds=None):
    if os.path.isdir(path):
        z, transform = load_sdf_dir(path, load_bounds)
    else:
        import rasterio
        src = rasterio.open(path)
        if src.crs is not None and not src.crs.is_geographic:
            sys.exit("ERROR: DEM must be in geographic coordinates (EPSG:4326). "
                     "Re-run the gdal prep steps without reprojecting.")
        z = src.read(1).astype(np.float32)
        if src.nodata is not None:
            z[z == src.nodata] = np.nan
        transform = src.transform
    z[z < -1000] = np.nan            # SRTM voids (-32768) if nodata tag was missing
    nvoid = int(np.isnan(z).sum())
    if nvoid:
        print(f"WARNING: {nvoid} void/missing cells — filling with 0 m. "
              f"(Missing SDF tiles or unfilled SRTM voids.)", file=sys.stderr)
        z = np.nan_to_num(z, nan=0.0)
    return z, transform


def pixel_size_m(z, transform):
    """Mean ground resolution in metres at the raster's centre latitude."""
    lat_c = transform.f + transform.e * z.shape[0] / 2.0
    px_y = abs(transform.e) * M_PER_DEG_LAT
    px_x = abs(transform.a) * M_PER_DEG_LAT * math.cos(math.radians(lat_c))
    return (px_x + px_y) / 2.0


def build_water_mask(z, px_m):
    """True where a cell is open water (ocean or flattened lake/river).

    SRTM-derived DEMs store ocean as exactly 0 m and water bodies as large
    regions of exactly constant elevation, while real land carries 1-2 m of
    radar speckle. So: water = big connected blocks of cells that are 0 or
    locally dead-flat. A binary opening with a ~250 m kernel discards small
    flat patches (fields, lots, void-fill artifacts) that would otherwise
    match. Processed in row bands to keep peak memory low on large mosaics.
    """
    H, W = z.shape
    waterish = np.zeros((H, W), dtype=bool)
    band = 4000
    for r0 in range(0, H, band):
        r1 = min(H, r0 + band)
        a, b = max(0, r0 - 1), min(H, r1 + 1)      # 1-row overlap for the 3x3
        zz = z[a:b]
        flat = (ndimage.maximum_filter(zz, size=3, mode="nearest") ==
                ndimage.minimum_filter(zz, size=3, mode="nearest"))
        waterish[r0:r1] = (zz[r0 - a:r1 - a] == 0.0) | flat[r0 - a:r1 - a]
    k = max(3, int(round(250.0 / px_m)) | 1)
    water = ndimage.binary_opening(waterish, structure=np.ones((k, k), bool))
    pct = 100.0 * water.mean()
    print(f"Water mask: {pct:.1f}% of cells flagged as water "
          f"(excluded from scores)")
    return water


def water_padded(water):
    """Water mask dilated a few cells so shoreline-edge cells (where the 3x3
    flatness test cannot fire) are also off-limits as candidate sites."""
    return ndimage.binary_dilation(water, iterations=3)


def find_candidates(z, transform, window_m, min_relief, max_candidates, coarse=0):
    """Stage 1: cells that are the local max within `window_m` AND stand at least
    `min_relief` metres above the local mean. Local-max test doubles as
    non-maximum suppression (one candidate per hilltop per window).
    On high-res grids the filters run on a decimated copy (~90 m cells) and
    each candidate is then refined to the true full-res summit cell."""
    # mean ground resolution in metres (use centre latitude for the x scale)
    lat_c = transform.f + transform.e * z.shape[0] / 2.0
    px_y = abs(transform.e) * M_PER_DEG_LAT
    px_x = abs(transform.a) * M_PER_DEG_LAT * math.cos(math.radians(lat_c))
    px_m = (px_x + px_y) / 2.0
    if coarse <= 0:
        coarse = max(1, int(round(90.0 / px_m)))         # auto: ~90 m stage-1 grid
    zc = np.ascontiguousarray(z[::coarse, ::coarse]) if coarse > 1 else z
    cpx_m = px_m * coarse
    win_px = max(3, int(round(window_m / cpx_m)) | 1)    # odd

    print(f"Stage 1: local-max filter, decimation {coarse}x "
          f"(cell ~{cpx_m:.0f} m), window = {win_px} px (~{window_m/1000:.1f} km)")
    local_max = ndimage.maximum_filter(zc, size=win_px, mode="nearest")
    relief = zc - ndimage.uniform_filter(zc, size=win_px, mode="nearest")
    mask = (zc == local_max) & (relief >= min_relief)
    del local_max

    rows_c, cols_c = np.nonzero(mask)
    rel = relief[rows_c, cols_c]
    order = np.argsort(rel)[::-1][:max_candidates]
    rows_c, cols_c, rel = rows_c[order], cols_c[order], rel[order]
    if len(rows_c) == 0:
        return rows_c, cols_c, rel

    if coarse > 1:        # refine to the full-res summit cell near each candidate
        H, W = z.shape
        rows = np.empty(len(rows_c), dtype=np.int64)
        cols = np.empty(len(cols_c), dtype=np.int64)
        for i, (rc, cc) in enumerate(zip(rows_c, cols_c)):
            r0 = max(0, rc * coarse - coarse); r1 = min(H, rc * coarse + coarse + 1)
            c0 = max(0, cc * coarse - coarse); c1 = min(W, cc * coarse + coarse + 1)
            win = z[r0:r1, c0:c1]
            k = int(np.argmax(win))
            rows[i] = r0 + k // win.shape[1]
            cols[i] = c0 + k % win.shape[1]
    else:
        rows, cols = rows_c.astype(np.int64), cols_c.astype(np.int64)

    # Dedup: integer DEMs have flat summits, so several cells can tie for the
    # local max (and refine to the same point). Enforce one candidate per
    # window_m/2 separation, keeping the highest-relief one (input is already
    # sorted by relief descending).
    sep_px = max(1.0, (window_m / 2.0) / px_m)
    accepted = {}
    keep_idx = []
    for i in range(len(rows)):
        kr, kc = int(rows[i] // sep_px), int(cols[i] // sep_px)
        ok = True
        for nr in (kr - 1, kr, kr + 1):
            for nc in (kc - 1, kc, kc + 1):
                for (ar, ac) in accepted.get((nr, nc), ()):
                    if (rows[i] - ar) ** 2 + (cols[i] - ac) ** 2 < sep_px ** 2:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            accepted.setdefault((kr, kc), []).append((rows[i], cols[i]))
            keep_idx.append(i)
    keep_idx = np.array(keep_idx, dtype=np.int64)
    rows, cols, rel = rows[keep_idx], cols[keep_idx], rel[keep_idx]

    print(f"Stage 1: {len(rows)} candidates "
          f"(relief {rel.min():.0f}–{rel.max():.0f} m)")
    return rows, cols, rel


def load_boundary(geojson_path):
    """Load a GeoJSON boundary -> (prepared polygon, (lat_min, lon_min, lat_max, lon_max))."""
    try:
        import json
        from shapely.geometry import shape
        from shapely.ops import unary_union
        from shapely.prepared import prep
    except ImportError:
        sys.exit("--boundary requires shapely:  pip install shapely")

    with open(geojson_path) as f:
        gj = json.load(f)
    if gj.get("type") == "FeatureCollection":
        geoms = [shape(feat["geometry"]) for feat in gj["features"]]
    elif gj.get("type") == "Feature":
        geoms = [shape(gj["geometry"])]
    else:
        geoms = [shape(gj)]
    union = unary_union(geoms)
    lon0, lat0, lon1, lat1 = union.bounds
    return prep(union), (lat0, lon0, lat1, lon1)


def filter_boundary(rows, cols, relief, transform, poly):
    """Keep only candidates whose lat/lon falls inside the boundary polygon(s)."""
    from shapely.geometry import Point
    t = transform
    keep = np.array([
        poly.contains(Point(t.c + t.a * (c + 0.5), t.f + t.e * (r + 0.5)))
        for r, c in zip(rows, cols)
    ], dtype=bool)
    print(f"Boundary filter: {keep.sum()} of {len(rows)} candidates inside polygon")
    return rows[keep], cols[keep], relief[keep]


def score_candidate(z, transform, row, col, obs_h, radius_m, n_az, step_m,
                    water=None):
    """Stage 2: approximate visible area (m^2) from one candidate.
    Casts n_az rays, samples every step_m metres, applies 4/3-earth curvature
    drop, and marks a sample visible if its elevation angle exceeds the running
    horizon angle along the ray. Each visible sample contributes its annulus
    segment d * step * (2*pi/n_az) to the area."""
    h, w = z.shape
    t = transform
    lon0 = t.c + t.a * (col + 0.5)
    lat0 = t.f + t.e * (row + 0.5)
    m_per_deg_lon = M_PER_DEG_LAT * math.cos(math.radians(lat0))

    az = np.linspace(0.0, 2.0 * np.pi, n_az, endpoint=False)
    d = np.arange(step_m, radius_m + step_m, step_m, dtype=np.float32)     # (nd,)
    de = np.outer(np.sin(az), d)                                           # east  (n_az, nd)
    dn = np.outer(np.cos(az), d)                                           # north

    cols_f = (lon0 + de / m_per_deg_lon - t.c) / t.a
    rows_f = (lat0 + dn / M_PER_DEG_LAT - t.f) / t.e
    rr = np.rint(rows_f).astype(np.int32)
    cc = np.rint(cols_f).astype(np.int32)
    inb = (rr >= 0) & (rr < h) & (cc >= 0) & (cc < w)

    zs = np.full(rr.shape, np.nan, dtype=np.float32)
    zs[inb] = z[rr[inb], cc[inb]]

    z0 = z[row, col] + obs_h
    ang = (zs - d * d / (2.0 * R_EFF) - z0) / d          # small-angle tangent; NaN off-DEM

    # visible if angle beats the max of all strictly-previous samples on the ray.
    # NaN (off-DEM) poisons the running max -> everything past the edge is invisible.
    prev = np.concatenate(
        [np.full((n_az, 1), -np.inf, dtype=np.float32),
         np.maximum.accumulate(ang[:, :-1], axis=1)], axis=1)
    vis = ang > prev

    if water is not None:        # water still occludes, but earns no score
        land = np.zeros(rr.shape, dtype=bool)
        land[inb] = ~water[rr[inb], cc[inb]]
        vis &= land

    area = float((vis * (d * step_m * (2.0 * np.pi / n_az))).sum())
    return area


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dem", help="GeoTIFF/VRT DEM in EPSG:4326, OR a directory "
                               "of .sdf/.sdf.bz2 tiles")
    p.add_argument("--out", default="candidates.csv", help="output CSV path")
    p.add_argument("--name-prefix", default=None,
                   help="prefix for the site_name column, producing names "
                        "like <prefix>_r001 (default: the --out filename "
                        "stem, e.g. pa_candidates.csv -> pa_candidates_r001)")
    p.add_argument("--boundary", default=None,
                   help="GeoJSON polygon (e.g. state boundary): restrict "
                        "candidates to inside it, while rays still use the "
                        "full DEM extent")
    p.add_argument("--obs-height", type=float, default=10.0,
                   help="observer/antenna height above ground, m (default 10)")
    p.add_argument("--radius-km", type=float, default=80.0,
                   help="max analysis radius, km (default 80)")
    p.add_argument("--azimuths", type=int, default=120,
                   help="rays per candidate (default 120 = 3 deg)")
    p.add_argument("--step-m", type=float, default=90.0,
                   help="sample spacing along rays, m (default 90)")
    p.add_argument("--window-km", type=float, default=5.0,
                   help="stage-1 local-max window, km (default 5)")
    p.add_argument("--min-relief", type=float, default=30.0,
                   help="stage-1 min relief above local mean, m (default 30)")
    p.add_argument("--max-candidates", type=int, default=4000,
                   help="cap on stage-1 candidates passed to stage 2 (default 4000)")
    p.add_argument("--top", type=int, default=100,
                   help="number of ranked points written/printed (default 100)")
    p.add_argument("--bbox", type=float, nargs=4, default=None,
                   metavar=("LATMIN", "LONMIN", "LATMAX", "LONMAX"),
                   help="area of interest if no --boundary is given; with a "
                        "large SDF set, one of the two is required")
    p.add_argument("--coarse", type=int, default=0,
                   help="stage-1 decimation factor (default 0 = auto, ~90 m "
                        "cells; e.g. 3 on 1-arcsec data)")
    p.add_argument("--water", choices=["exclude", "include"], default="exclude",
                   help="'exclude' (default): visible ocean/lake area does not "
                        "count toward the score; 'include': old behavior")
    args = p.parse_args()

    poly = None
    aoi = args.bbox            # (lat_min, lon_min, lat_max, lon_max)
    if args.boundary:
        poly, aoi = load_boundary(args.boundary)

    load_bounds = None
    if aoi is not None:        # pad area of interest by the analysis radius
        la0, lo0, la1, lo1 = aoi
        dlat = args.radius_km / 111.32
        dlon = args.radius_km / (111.32 * math.cos(math.radians((la0 + la1) / 2)))
        load_bounds = (la0 - dlat, lo0 - dlon, la1 + dlat, lo1 + dlon)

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
    if poly is not None:
        rows, cols, relief = filter_boundary(rows, cols, relief, transform, poly)
    elif args.bbox is not None:
        t = transform
        lats = t.f + t.e * (rows + 0.5)
        lons = t.c + t.a * (cols + 0.5)
        la0, lo0, la1, lo1 = args.bbox
        keep = (lats >= la0) & (lats <= la1) & (lons >= lo0) & (lons <= lo1)
        print(f"BBox filter: {keep.sum()} of {len(rows)} candidates inside box")
        rows, cols, relief = rows[keep], cols[keep], relief[keep]
    if len(rows) == 0:
        sys.exit("No candidates survived stage 1 — lower --min-relief "
                 "or check the --boundary/--bbox area.")

    radius_m = args.radius_km * 1000.0
    print(f"Stage 2: scoring {len(rows)} candidates "
          f"({args.azimuths} az x {int(radius_m/args.step_m)} samples each)...")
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
    t = transform
    prefix = args.name_prefix or re.sub(
        r"[^A-Za-z0-9._-]+", "_",
        os.path.splitext(os.path.basename(args.out))[0]).strip("._-") or "scout"
    with open(args.out, "w", newline="") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(["rank", "site_name", "lat", "lon",
                       "elev_m", "relief_m", "score_km2"])
        for rank, i in enumerate(order, 1):
            r, c = int(rows[i]), int(cols[i])
            lat = t.f + t.e * (r + 0.5)
            lon = t.c + t.a * (c + 0.5)
            wcsv.writerow([rank, f"{prefix}_r{rank:03d}",
                           f"{lat:.5f}", f"{lon:.5f}",
                           f"{z[r, c]:.0f}", f"{relief[i]:.0f}",
                           f"{scores[i] / 1e6:.1f}"])

    print(f"\nWrote {min(args.top, len(order))} points to {args.out}\n")
    print(f"{'rank':>4} {'lat':>10} {'lon':>11} {'elev_m':>7} {'score_km2':>10}")
    for rank, i in enumerate(order[:20], 1):
        r, c = int(rows[i]), int(cols[i])
        lat = t.f + t.e * (r + 0.5)
        lon = t.c + t.a * (c + 0.5)
        print(f"{rank:>4} {lat:>10.5f} {lon:>11.5f} "
              f"{z[r, c]:>7.0f} {scores[i]/1e6:>10.1f}")


if __name__ == "__main__":
    main()
