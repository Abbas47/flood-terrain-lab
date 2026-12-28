# Flood and terrain screening lab

[![Tests](https://github.com/Abbas47/flood-terrain-lab/actions/workflows/tests.yml/badge.svg)](https://github.com/Abbas47/flood-terrain-lab/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Delineate a D8 catchment from a DEM and calculate event runoff depth and volume with the SCS Curve Number method.** This is terrain/runoff screening, not a flood inundation model.

## Checked on a real river: the Logan River, Utah

<img src="examples/logan/map.png" alt="Logan River catchment delineated from a 30 m DEM" width="420">

- **Area:** 558.5 km² at USGS gauge 10109000, against 554.3 km² (214 mi²) published by the USGS, a difference of +0.8%.
- **Against TauDEM:** the filled surface and the catchment are identical, cell for cell. Flow directions match on 99.94% of sloping cells.
- **A caution:** the deepest depression that gets filled is Peter Sinks, a real limestone sinkhole. Filling routes it to the river overland, which may not be what happens.

See the [full case study](examples/logan/README.md).

## Curve numbers checked on 301 real storms

![Observed storms and fitted curve numbers](examples/runoff/storms.png)

The runoff method was compared with USGS streamflow in four US catchments. Each storm was predicted from curve numbers fitted on other storms.

- **One curve number per catchment is not reliable.** It beat a simple constant runoff percentage in two catchments and lost in the other two.
- **Starting wetness matters more.** Separate curve numbers for wet and dry starts cut the error in all four catchments, and beat the simple percentage in three.

See the [full runoff check](examples/runoff/README.md).

## Synthetic demo

![Synthetic terrain and delineated drainage](examples/synthetic/preview.png)

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m flood_lab demo --output demo-output
python -m pytest -q
```

The demo carves a branching valley network into random terrain with a simple erosion model, digs a closed depression, fills it, resolves flow paths, delineates the largest catchment and calculates runoff for 100 mm rainfall and CN=75. It also illustrates DEM error comparison on separately generated paired survey samples. None of those samples are field observations.

## Real DEM workflow

```bash
python -m flood_lab run --dem data/projected_dem.tif \
  --outlet-row 63 --outlet-col 32 --snap-cells 2 \
  --rainfall-mm 100 --curve-number 75 --output run-output
```

Use an axis-aligned raster in a projected CRS with horizontal metre units. Elevations are assumed to be metres; verify the vertical datum. Leave out the rainfall and curve number to analyse terrain only.

- **Outlet:** zero-based row and column. `--snap-cells N` moves it to the largest accumulation within N cells (default 0, no snapping). An outlet one cell off the channel gives a tiny catchment, but a large N can jump to the wrong stream, so check the map.
- **Nodata:** treated like the raster edge, as an open boundary that water can leave through. A gap inside the study area therefore acts as an outlet. If `catchment_cells_on_open_boundary` in the report is above zero, the catchment may be cut off.
- **Size:** everything is held in memory, up to four million cells. On one CPU core, routing took about 3 s for the 1.6 million cell Logan DEM and about 9 s for a random four million cell grid.

```mermaid
flowchart LR
 A[Projected DEM] --> B[Priority-flood conditioning]
 B --> C[D8 receivers + accumulation]
 C --> D[Explicit outlet catchment]
 E[Rainfall + curve number] --> F[SCS event runoff]
 D --> G[Catchment area]
 F --> H[Event volume]
 G --> H
```

## Numerical methods

- **Depression filling:** priority-flood raises pits to their spill elevations, with a plain queue inside depressions for speed ([Barnes and others, 2014](https://doi.org/10.1016/j.cageo.2013.04.024)). Parent links resolve flat areas to an open raster boundary.
- **D8 routing:** each cell chooses its steepest downhill neighbour by elevation drop divided by plan distance. Flat areas follow parent links.
- **Accumulation:** traversal from ridges to outlets counts contributing cells including the current cell. Cycles are rejected.
- **Catchment:** reverse traversal finds cells draining to the explicit outlet.
- **Runoff:** `S = 25400/CN − 254` in mm; `Ia = 0.2S`; runoff `Q = (P−Ia)² / (P+0.8S)` when `P > Ia`, otherwise zero.
- **Observed events:** `flood_lab/events.py` finds storms in hourly rainfall, separates direct runoff with a straight baseline and fits curve numbers to the result.
- **Volume:** `Q / 1000 × catchment area in m²`. No peak discharge or hydrograph is inferred from that volume.

Outputs: conditioned DEM, contributing-cell counts, binary catchment, event-runoff raster, JSON assumptions/report and a preview. Tests check a known sink spill elevation, nodata boundaries, outlet snapping, flat drainage without cycles, diagonal distance, SCS boundary cases and volume consistency.

## DEM validation

`dem_metrics(predicted, surveyed)` computes RMSE, MAE and signed bias from paired elevations. Compare candidates on one selection subset, then evaluate the selected DEM on independent holdout points. Preserve survey benchmarks and vertical datums. The committed example follows that split using synthetic paired samples; it does not select an actual satellite DEM or preserve/merge survey elevations into a surface.

The real-data comparison command accepts a paired CSV with `survey_m`, `split` (`selection` or `holdout`) and candidate columns such as `copernicus_m,aw3d_m`. Include at least three samples per split; use independently surveyed, spatially representative holdout points. It selects on selection RMSE and reports both splits without using holdout to choose a candidate:

```bash
python -m flood_lab compare --csv-path data/paired-elevations.csv --output comparison.json
```

## Scientific boundaries

The current run uses spatially uniform CN and rainfall. It has no calibrated loss model, channel routing, rainfall frequency analysis, return period, hydraulic solver or independent flood extent/depth validation. Open raster boundaries and depression filling can change delineation. Inspect the maps and fill depths. For real flood engineering, this project can prepare screening inputs; HEC-RAS or another validated hydraulic model and observations are separate work.

The terrain part is checked on one real catchment. The runoff method is checked on storms in four other catchments, where a single curve number performed poorly in two. Do not use a handbook curve number for design without local events. Independent survey points, spatial CN mapping and flood extent validation are still missing.

See [development and provenance](DEVELOPMENT.md). Code and synthetic fixtures: MIT.

## Verification

The workflow above runs tests and the synthetic demo on Python 3.11 and 3.12;
check the badge or Actions tab for the current result. Outputs in `examples/synthetic` use
simulated inputs; those in `examples/logan` and `examples/runoff` come from real data.
