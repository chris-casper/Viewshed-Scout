#!/usr/bin/env python3
"""
csv2kmz.py — convert a viewshed_scout candidates.csv into a KMZ

Designed to be used with Google Earth / Google Maps / ATAK.

Points are tiered by score: top 10% red, next 25% orange, remainder yellow. Should change to green, yellow, orange?

Each placemark carries rank, elevation, relief, and score in its balloon and
in ExtendedData (so Google Earth's table view works too).

Usage:
  python3 csv2kmz.py candidates.csv
  python3 csv2kmz.py candidates.csv -o pa_sites.kmz --name "PA Mesh Sites"

Only needs the Python standard library.
"""

import argparse
import csv
import os
import sys
import zipfile
from xml.sax.saxutils import escape

# KML colors are aabbggrr
STYLES = [
    ("tier1", "ff241ced", 1.3),   # red, slightly larger
    ("tier2", "ff0085ff", 1.1),   # orange
    ("tier3", "ff00d7ff", 1.0),   # yellow
]
ICON = "http://maps.google.com/mapfiles/kml/shapes/placemark_circle.png"


def read_rows(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"No data rows found in {path}")
    need = {"lat", "lon"}
    if not need.issubset(rows[0].keys()):
        sys.exit(f"CSV must have at least 'lat' and 'lon' columns; "
                 f"found: {', '.join(rows[0].keys())}")
    return rows


def tier_for(index, total):
    if index < max(1, round(total * 0.10)):
        return "tier1"
    if index < max(2, round(total * 0.35)):
        return "tier2"
    return "tier3"


def build_kml(rows, doc_name):
    out = []
    out.append('<?xml version="1.0" encoding="UTF-8"?>')
    out.append('<kml xmlns="http://www.opengis.net/kml/2.2">')
    out.append(f"<Document><name>{escape(doc_name)}</name>")
    out.append("<description>Viewshed-ranked candidate node sites "
               "(score_km2 = approx visible area within analysis radius)"
               "</description>")

    for sid, color, scale in STYLES:
        out.append(
            f'<Style id="{sid}"><IconStyle><color>{color}</color>'
            f"<scale>{scale}</scale><Icon><href>{ICON}</href></Icon>"
            f"</IconStyle><LabelStyle><scale>0.8</scale></LabelStyle></Style>")

    # rows are assumed pre-sorted by rank/score; sort defensively if rank exists
    if "rank" in rows[0]:
        rows = sorted(rows, key=lambda r: int(float(r["rank"])))

    for i, r in enumerate(rows):
        lat, lon = float(r["lat"]), float(r["lon"])
        rank = r.get("rank", str(i + 1))
        site = (r.get("site_name") or "").strip()
        name = site if site else f"#{rank}"
        if r.get("score_km2"):
            name += f" — {float(r['score_km2']):,.0f} km²"

        desc_lines = [f"<b>Rank {escape(rank)}</b>"]
        if site:
            desc_lines.insert(0, f"<b>{escape(site)}</b>")
        for key, label, unit in (("elev_m", "Elevation", "m"),
                                 ("relief_m", "Local relief", "m"),
                                 ("score_km2", "Visible area", "km²")):
            if r.get(key):
                desc_lines.append(f"{label}: {escape(r[key])} {unit}")
        desc_lines.append(f"Coords: {lat:.5f}, {lon:.5f}")
        desc = "<br/>".join(desc_lines)

        ext = "".join(
            f'<Data name="{escape(k)}"><value>{escape(v)}</value></Data>'
            for k, v in r.items() if v not in (None, ""))

        out.append(
            f"<Placemark><name>{escape(name)}</name>"
            f"<styleUrl>#{tier_for(i, len(rows))}</styleUrl>"
            f"<description><![CDATA[{desc}]]></description>"
            f"<ExtendedData>{ext}</ExtendedData>"
            f"<Point><coordinates>{lon:.6f},{lat:.6f},0</coordinates></Point>"
            f"</Placemark>")

    out.append("</Document></kml>")
    return "\n".join(out)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", help="candidates CSV (needs lat & lon columns)")
    p.add_argument("-o", "--out", default=None,
                   help="output .kmz path (default: <csv name>.kmz)")
    p.add_argument("--name", default="Viewshed Candidates",
                   help="document name shown in Google Earth")
    args = p.parse_args()

    rows = read_rows(args.csv)
    kml = build_kml(rows, args.name)

    out = args.out or os.path.splitext(args.csv)[0] + ".kmz"
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", kml)
    print(f"Wrote {len(rows)} placemarks to {out}")


if __name__ == "__main__":
    main()
