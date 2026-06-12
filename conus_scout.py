#!/usr/bin/env python3
"""
conus_scout.py —  Regional or country viewshed optimized discovery tool

Written by Chris Casper
Version: 2.0
Date: 2026.06.09

Use conus_scout over a large region.
Use viewshed_scout for states
Use spot_viewshed_scout for cities

conus_scout is just viewshed_scout that works in memory-safe chunks, then merge 
the results into a single global top-N list. 

Must sit in the same directory as viewshed_scout.py; each chunk is
run in a fresh subprocess so memory is fully released between chunks.

How it works:
  - The region is partitioned into --chunk-deg boxes. Candidates are limited
    to each box (--bbox), but terrain is loaded with the full --radius-km
    margin around it. Scores are seamless across chunk borders.
  - Each chunk writes to its own CSV into --workdir. Completed chunks are
    skipped on re-run, so an interrupted job resumes where it left off. In 
    theory, more testing needed
  - Results are merged, deduplicated (min separation = window_km/2), re-ranked
    by score, and the global top --top written to --out.

Usage:

  python3 conus_scout.py data/30m-US --top 1000 --out conus_top1000.csv
  python3 conus_scout.py data/30m-US --bounds 36 -110 44 -100 --top 200
  
  
"""

import argparse
import csv
import math
import os
import subprocess
import sys
import time

SCOUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "viewshed_scout.py")

# messages from viewshed_scout that mean "nothing here", not "error". Think large lakes or oceans
BENIGN = ("No matching .sdf tiles", "No candidates survived stage 1",
          "No candidates inside")


def frange_chunks(lo, hi, step):
    v = lo
    while v < hi - 1e-9:
        yield v, min(v + step, hi)
        v += step


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dem", help="directory of .sdf/.sdf.bz2 tiles (or GeoTIFF)")
    p.add_argument("--out", default="region_top.csv", help="final merged CSV")
    p.add_argument("--name-prefix", default=None,
                   help="prefix for the site_name column in the merged CSV, "
                        "producing names like <prefix>_r001 from the FINAL "
                        "global rank (default: the --out filename stem)")
    p.add_argument("--top", type=int, default=1000,
                   help="global top-N to keep after merging (default 1000)")
    p.add_argument("--bounds", type=float, nargs=4,
                   default=[24.0, -125.0, 50.0, -66.0],
                   metavar=("LATMIN", "LONMIN", "LATMAX", "LONMAX"),
                   help="region to cover (default: CONUS 24 -125 50 -66)")
    p.add_argument("--chunk-deg", type=float, default=5.0,
                   help="chunk size in degrees (default 5; keeps each chunk "
                        "in the 2-4 GB RAM range on 1-arcsec data)")
    p.add_argument("--workdir", default="scout_chunks",
                   help="directory for per-chunk CSVs (default scout_chunks/)")
    p.add_argument("--per-chunk-top", type=int, default=2000,
                   help="candidates each chunk contributes to the merge pool "
                        "(default 2000)")
    # passthrough tuning args (same names/defaults as viewshed_scout.py, must match)
    p.add_argument("--obs-height", type=float, default=10.0)
    p.add_argument("--radius-km", type=float, default=80.0)
    p.add_argument("--azimuths", type=int, default=120)
    p.add_argument("--step-m", type=float, default=90.0)
    p.add_argument("--window-km", type=float, default=5.0)
    p.add_argument("--min-relief", type=float, default=30.0)
    p.add_argument("--max-candidates", type=int, default=4000)
    p.add_argument("--coarse", type=int, default=0)
    p.add_argument("--water", choices=["exclude", "include"],
                   default="exclude")
    args = p.parse_args()

    if not os.path.exists(SCOUT):
        sys.exit(f"ERROR: viewshed_scout.py not found next to this script "
                 f"({SCOUT})")
    os.makedirs(args.workdir, exist_ok=True)

    la0, lo0, la1, lo1 = args.bounds
    chunks = [(a0, b0, a1, b1)
              for a0, a1 in frange_chunks(la0, la1, args.chunk_deg)
              for b0, b1 in frange_chunks(lo0, lo1, args.chunk_deg)]
    print(f"Region {args.bounds} -> {len(chunks)} chunks of "
          f"{args.chunk_deg} deg\n")

    t_start = time.time()
    done = 0
    for ci, (a0, b0, a1, b1) in enumerate(chunks, 1):
        tag = f"chunk_{a0:+06.1f}_{b0:+07.1f}".replace(".", "p")
        out_csv = os.path.join(args.workdir, tag + ".csv")
        marker = os.path.join(args.workdir, tag + ".empty")
        if os.path.exists(out_csv) or os.path.exists(marker):
            done += 1
            continue

        cmd = [sys.executable, SCOUT, args.dem,
               "--bbox", str(a0), str(b0), str(a1), str(b1),
               "--top", str(args.per_chunk_top),
               "--out", out_csv,
               "--obs-height", str(args.obs_height),
               "--radius-km", str(args.radius_km),
               "--azimuths", str(args.azimuths),
               "--step-m", str(args.step_m),
               "--window-km", str(args.window_km),
               "--min-relief", str(args.min_relief),
               "--max-candidates", str(args.max_candidates),
               "--coarse", str(args.coarse),
               "--water", args.water]
        elapsed = time.time() - t_start
        eta = elapsed / max(1, done) * (len(chunks) - ci + 1) if done else 0
        print(f"[{ci}/{len(chunks)}] lat {a0}..{a1}, lon {b0}..{b1} "
              f"(elapsed {elapsed/60:.0f} min"
              + (f", eta ~{eta/60:.0f} min)" if done else ")"), flush=True)
        t_chunk = time.time()
        res = subprocess.run(cmd, capture_output=True, text=True)
        chunk_s = time.time() - t_chunk
        if res.returncode != 0:
            msg = (res.stderr + res.stdout).strip()
            if any(b in msg for b in BENIGN):
                open(marker, "w").close()      # ocean / flat chunk: skip forever
                print(f"    (no sites in this chunk, {chunk_s:.1f} s)")
            else:
                print(res.stdout)
                sys.exit(f"Chunk failed:\n{res.stderr}")
        else:
            # show the chunk's best site as a progress breadcrumb to stdio. Add argument to mute?
            for line in res.stdout.splitlines():
                if line.strip().startswith("1 "):
                    print("    best: " + line.strip())
                    break
            print(f"    chunk done in {chunk_s:.1f} s")
        done += 1

    # ---- merge ----
    pool = []
    for fn in sorted(os.listdir(args.workdir)):
        if not fn.endswith(".csv"):
            continue
        with open(os.path.join(args.workdir, fn), newline="") as f:
            for r in csv.DictReader(f):
                pool.append((float(r["score_km2"]), float(r["lat"]),
                             float(r["lon"]), r))
    if not pool:
        sys.exit("Merge: no candidates found in any chunk.")
    pool.sort(key=lambda x: -x[0])
    print(f"\nMerge pool: {len(pool)} candidates from all chunks")

    # greedy dedup by distance, same min separation rule as stage 1. Yay math. 
    # See https://ieeexplore.ieee.org/document/10476129/
    sep_km = args.window_km / 2.0
    kept, occupied = [], {}
    for score, lat, lon, r in pool:
        kx = int(lat * 111.32 / sep_km)
        ky = int(lon * 111.32 * math.cos(math.radians(lat)) / sep_km)
        clash = False
        for nx in (kx - 1, kx, kx + 1):
            for ny in (ky - 1, ky, ky + 1):
                for (alat, alon) in occupied.get((nx, ny), ()):
                    dx = (lat - alat) * 111.32
                    dy = (lon - alon) * 111.32 * math.cos(math.radians(lat))
                    if dx * dx + dy * dy < sep_km * sep_km:
                        clash = True
                        break
                if clash:
                    break
            if clash:
                break
        if not clash:
            occupied.setdefault((kx, ky), []).append((lat, lon))
            kept.append(r)
            if len(kept) >= args.top:
                break

    stem = os.path.splitext(os.path.basename(args.out))[0]
    prefix = args.name_prefix or "".join(
        c if (c.isalnum() or c in "._-") else "_" for c in stem
    ).strip("._-") or "conus"
    fields = ["rank", "site_name", "lat", "lon", "elev_m", "relief_m",
              "score_km2"]
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields)
        for rank, r in enumerate(kept, 1):
            # names come from the FINAL merged rank; any site_name written
            # by per-chunk runs is meaningless after dedup and is discarded
            w.writerow([rank, f"{prefix}_r{rank:03d}"]
                       + [r.get(k, "") for k in fields[2:]])
    total_s = time.time() - t_start
    print(f"Wrote top {len(kept)} sites to {args.out} "
          f"(total run duration {total_s:.1f} s)")


if __name__ == "__main__":
    main()
