# Viewshed-Scout


![US Map](/assets/US-points.png)

A set of Python scripts that cheaply/quickly scan terrain data and spit out a ranked list of the best line-of-sight spots. 

It's intended shortlist candidate sites for [Meshtastic](https://meshtastic.org/) and [MeshCore](https://meshcore.co.uk/) node placement *before* you burn hours running full RF simulations.

This gives you general places to look. Eyeball those spots and then run [RF-Sim](https://github.com/chris-casper/RF-Sim) (or signalserver directly) to get a realistic outcome based on physics simulator. Viewshed is computationally way, way lighter than RF propagation. And we cheat on that too. So the workflow is: scout thousands or millions of points cheaply here, then run the survivors through RF-Sim for actual coverage plots. On a good but not awesome PC you could process the entire US in 100 minutes, all in 90x90m grids with no gaps.

I wrote 3 versions for different scales. They all use viewshed_scout.py as the engine. 

* Use `conus_scout.py` for large regions or the whole country. 
* Use `viewshed_scout.py` for states
* Use `spot_viewshed_scout.py` for cities ("best spot within 25 km of these coords")
* Use `csv2kmz.py` to turn any of the outputs into pins for Google Earth, ATAK, etc

All of these will work anywhere in the world, it's just defaulted to US. 

Designed and tested on WSL (Debian), should run anywhere Python does. Uses the **same SDF terrain tiles as signalserver**, so if you already have a working RF-Sim setup, there is zero additional terrain prep. Otherwise, read the RF-SIM README to do terrain tiles. 

WARNING: The ranking logic math is totally solid (trust me bro), but a viewshed score is not an RF plot. It ignores Fresnel zones, diffraction, and foliage. Always validate finalists with signalserver or RF-SIM!

## **How It Works**

Brute-forcing a full viewshed from every cell in a state would take years, so this runs a coarse-to-fine cheat funnel. Think of it as extreme 80/20 rule, repeated millions of times.

1. **Candidate filtering.** Every ~90 m cell of terrain gets checked. A cell becomes a candidate only if it's the highest point within `--window-km` (default 5 km) AND stands at least `--min-relief` meters above the surrounding mean. One candidate per hilltop, snapped to the exact 30 m summit cell.
2. **Water masking.** SRTM stores ocean as exactly 0 m and flattens lakes to constant elevation, so water is detected from the terrain data — no shapefiles needed. Visible water doesn't count toward scores (otherwise every ranking is just "hills that stare at the ocean"), and candidates sitting on reservoirs get dropped. THIS IS IMPERFECT. Salt flats and such will also be excluded.
3. **Scoring.** Each candidate gets 120 rays cast out to `--radius-km`, sampled every 90 m, with 4/3-earth curvature (the RF model, not the optical one). The score is the approximate **visible land area in km²**.
4. **Dedup + ranking.** Minimum separation between output points is half the window size, so you don't get 40 pins on the same ridge.

`conus_scout.py` adds chunking. Otherwise you'd need 70-100GB of RAM. It grids the region into 5° boxes, runs each in a fresh subprocess, and merges into one global top-N. Interrupted runs allegedly resume where they left off, that needs testing from noble volunteers.

## **Requirements**

Have recent python3 and pip installed. 

```
# Must-haves
pip install numpy scipy

# Only needed if you use --boundary (state outlines) with viewshed_scout, but install it anyways
pip install shapely

# Alternative, which I use to avoid .venv
# sudo apt install python3-numpy python3-scipy python3-shapely

# Only needed for the ogr2ogr one-liner that extracts a state boundary
sudo apt install gdal-bin

```

All four scripts must sit in the same directory — `spot_viewshed_scout.py` and `conus_scout.py` import/call `viewshed_scout.py` so the math lives in one place, one throat to strangle for math bugs. 
`csv2kmz.py` can run anywhere, it just manipulates text. 

## **Terrain Tiles**

Point the scripts at the same SDF directory your signalserver `-sdf` flag uses. Both the SPLAT colon naming (`40:41:76:77.sdf`) and the signalserver/Windows underscore naming (`40_41_76_77-hd.sdf`) work, standard 90m and `-hd` 30m both supported, `.sdf.bz2` too. It's supported because I'm tired of converting name formats.

Don't have SDF tiles yet? Downloading the HGT files and converting them (including the dockerized parallel conversion for CONUS-scale sets) is covered in [RF-Sim — Large Scale Terrain Processing](https://github.com/chris-casper/RF-Sim#large-scale-terrain-processing). Do that first, come back here after. Docker solution is janky but worked for me so will redo later. 

A GeoTIFF/VRT mosaic in EPSG:4326 also works as input if that's what you have, but SDF is the path of least resistance since you need it for signalserver anyway.

WSL note: terrain reads off `/mnt/c` are slow. For big runs, copy the tiles you need into the Linux filesystem (`~/sdf-us`) first. Roughly 3x faster loading, but eats up double the disk space.

## **Usage**


![PA Map](/assets/PA-points.png)

### viewshed_scout.py — state scale

Takes <2 minutes for a decently large state. 

```
# Grab a state boundary. This is one time setup, from Census cartographic files. No idea why they distribute this but very useful. 
wget https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_state_500k.zip
unzip cb_2024_us_state_500k.zip
# change state here
ogr2ogr -f GeoJSON -where "STUSPS = 'PA'" pa_boundary.geojson cb_2024_us_state_500k.shp

# Your actual run command
python3 viewshed_scout.py data/30m-US \
    --boundary pa_boundary.geojson \
    --obs-height 15 \
    --radius-km 80 \
    --top 100 \
    --out pa_candidates.csv
```

Candidates are restricted to inside the boundary, but rays see the full terrain past the border — so a site near the Mason-Dixon line is scored fairly against real Maryland ridges, not a void.

There is wonkiness around state borders, especially if you don't have oversized SDF/HGT coverage. I may fix later. 


![Pittsburgh Map](/assets/Pittsburgh-points.png)

### spot_viewshed_scout.py — city scale

This is insanely vast. Think 25 seconds 


```
python3 spot_viewshed_scout.py data/30m-US --center 40.0379 -76.3055 --search-km 25

# Comma format straight from Google Maps works too. I'm tired of changing the Google Maps format dash from unicode to ascii. 
python3 spot_viewshed_scout.py data/30m-US --center "40.0379, -76.3055" --search-km 25
```

West longitudes are NEGATIVE. It will warn you if you forget the minus sign, because everyone forgets the minus sign if they're not copying from Google.

For small search areas, tighten the candidate spacing: `--window-km 1.5 --min-relief 15`.


### conus_scout.py — region / country scale

It can do all of CONUS and big chunks of Canada/Mexico in 100 minutes. 

```
python3 conus_scout.py ~/sdf-us --top 1000 --obs-height 15 --out conus_top1000.csv

# Or a sub-region
python3 conus_scout.py ~/sdf-us --bounds 36 -110 44 -100 --top 200
```

It outputs to stdio progress, per-chunk timing, and ETA print as it goes. It's inaccurate but fine. Gets more accurate as it goes. 
If it dies or you Ctrl-C, run the same command again — finished chunks are cached in `--workdir` and skipped. Nuke the work folder if possible, the chunk cache does NOT know about parameter changes so if you change the arg's, you will have inconsistent data. Fine if you rerun same EXACT command.

Also expect the raw national top-1000 to be very Rockies-heavy, because duh. A Colorado fourteener sees 5-10x the land of the best Appalachian ridge. That's physics, not a bug. 
For per-region picks, run smaller `--bounds` or mine the per-chunk CSVs in the workdir.

### csv2kmz.py — make it clickable

Built to make it easy to visualize, takes fraction of a second and KMZ is tiny.

```
python3 csv2kmz.py pa_candidates.csv -o pa_sites.kmz --name "PA Mesh Sites"
```

Works on the output of all three scouts. Top 10% of points are red, next 25% orange, rest yellow. Every CSV column rides along in the placemark data, balloon shows rank / elevation / relief / score.

I need to change color scheme, but meh whenever. I wanted to contrast from my RF-SIM color scheme during testing. It doesn't look great.


## **Arguments**

Shared by all three scout scripts (or should be):

| Argument | Default | What it does |
|---|---|---|
| `dem` (positional) | — | SDF tile directory, or a GeoTIFF/VRT in EPSG:4326 |
| `--out` | varies | Output CSV path |
| `--top` | 100 / 25 / 1000 | How many ranked points to keep, can be any realistic integer |
| `--obs-height` | 10 | Antenna height above ground in meters. Use your actual mast height — it matters a lot on rounded summits |
| `--radius-km` | 80 | Viewshed analysis radius. Scores are only comparable between runs with the same value |
| `--azimuths` | 120 | Rays per candidate (120 = one every 3°). More = slower + slightly more accurate |
| `--step-m` | 90 | Sample spacing along each ray |
| `--window-km` | 5 | Candidate spacing: one candidate per hilltop per window. Smaller = denser candidates, slower run |
| `--min-relief` | 30 | Candidate must stand this many meters above the local mean. Raise in mountains, lower in flat country |
| `--max-candidates` | 4000 | Cap on candidates passed to scoring |
| `--coarse` | 0 (auto) | Stage-1 decimation factor. Auto picks ~90 m cells (3x on 30m data). Leave it alone |
| `--water` | exclude | `exclude`: visible ocean/lake doesn't count toward score. `include`: old behavior, water counts |

Tool-specific:

| Argument | Tool | What it does |
|---|---|---|
| `--boundary FILE.geojson` | viewshed_scout | Restrict candidates to inside a polygon (rays still use full terrain) |
| `--bbox LATMIN LONMIN LATMAX LONMAX` | viewshed_scout | Rectangle alternative to `--boundary`, no shapely needed |
| `--center LAT LON` | spot | Search center. Space or comma separated |
| `--search-km` | spot | Find candidates within this distance of center (default 25) |
| `--bounds LATMIN LONMIN LATMAX LONMAX` | conus | Region to cover (default: CONUS) |
| `--chunk-deg` | conus | Chunk size in degrees (default 5, keeps RAM in the 2-4 GB range) |
| `--workdir` | conus | Per-chunk CSV cache directory (default `scout_chunks/`) |
| `--per-chunk-top` | conus | Candidates each chunk contributes to the merge (default 2000) |

## **Output**

CSV, sorted best-first:

```
rank,lat,lon,elev_m,relief_m,score_km2
1,39.72736,-77.99264,627,267,1965.0
2,39.83458,-77.49514,640,120,1946.9
```

* `score_km2` — approximate visible **land** area within `--radius-km`. Higher square kilometers is better.
* `relief_m` — how far the point stands above its surroundings. High relief + mediocre score usually means a tall hill in a bowl.
* `spot_viewshed_scout` adds a `dist_km` column (distance from your center point). Handy for local planning.

The lat/lon columns drop straight into signalserver / RF-Sim's `gensite.sh` as TX coordinates.

## **Feeding RF-Sim**

Typical loop:

1. Scout a region using above scripts, get the top N
2. `csv2kmz.py` the CSV output, open in Google Earth, sanity-check sites to see which are practical
3. Run survivors through [RF-Sim](https://github.com/chris-casper/RF-Sim) for real ITM propagation plots
4. Cross-reference against the FCC ASR database for existing structures near your picks or start reaching out

Same SDF tiles feed both stages. THIS IS IMPORTANT. So the scout's score and the final RF plot can't disagree because of terrain differences.

## **Known Limits**

* A viewshed is line-of-sight only. LoRa tolerates some diffraction, so real coverage is usually a bit better than the viewshed suggests. Conversely, trees exist; SRTM is mostly bare-ish earth. It washes out, kinda.
* Genuinely flat land (salt flats, massive landfills, etc) trips the water detector and gets excluded from scores. Be aware when reading Western US results.
* Sites within `--radius-km` of the edge of your tile coverage are conservatively underscored (rays stop at the data edge). Keep one tile of margin past your area of interest.
* Scores between runs with different `--radius-km` / `--obs-height` / `--water` settings are mostly not comparable. Same settings, comparable.
* Scoring is **terrain geometry only**. It does not know about land ownership, tower availability, or grumpy landowners. YOU have to work that part.

## **How to Contribute**

Clone and submit pull requests. Or look for me on the Meshtastic or Meshcore discord, same username as here.

## **Acknowledgements**

The viewshed math, SDF format reverse-engineering (verified against splat's srtm2sdf.c, not vibes), and a large amount of the other hardcore math (boundaries especially) was done with AI assistance. 
Non-math code stuff was me. Which probably isn't a good thing, as I'm a SysAdmin by nature.
Intern was abused for some math assistance.

## **Donations**

This is free, open-source software. Donate a refreshing beverage to your local mesh.

CC BY-NC-SA 4.0 - Attribution-NonCommercial-ShareAlike 4.0 International

https://creativecommons.org/licenses/by-nc-sa/4.0/
