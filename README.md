# Flood and terrain screening lab

[![Tests](https://github.com/Abbas47/flood-terrain-lab/actions/workflows/tests.yml/badge.svg)](https://github.com/Abbas47/flood-terrain-lab/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Delineate a D8 catchment from a DEM and calculate event runoff depth and volume with the SCS Curve Number method.** This is terrain/runoff screening, not a flood inundation model.

![Synthetic terrain and delineated drainage](examples/synthetic/preview.png)

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m flood_lab demo --output demo-output
python -m pytest -q
```

The demo generates a synthetic valley and depression, fills the depression, resolves flow paths, delineates an interior valley outlet at row 48 / column 32 and calculates runoff for 100 mm rainfall and CN=75. It also illustrates DEM error comparison on separately generated paired survey samples. None of those samples are field observations.

## Real DEM workflow

```bash
python -m flood_lab run --dem data/projected_dem.tif \
  --outlet-row 63 --outlet-col 32 --rainfall-mm 100 \
  --curve-number 75 --output run-output
```

Use a complete, finite, axis-aligned raster in a projected CRS with horizontal metre units. Elevations are assumed to be metres; verify the vertical datum. Nodata is rejected rather than treated as terrain. The reference implementation is in memory and limits the raster to four million cells. Crop a study area first. Outlet indices are zero-based rows and columns; no automatic snapping is performed.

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

- **Depression filling:** priority-flood raises pits to their spill elevations. Parent links resolve flat areas to an open raster boundary.
- **D8 routing:** each cell chooses its steepest downhill neighbour by elevation drop divided by plan distance. Flat areas follow parent links.
- **Accumulation:** topological traversal counts contributing cells including the current cell. Cycles are rejected.
- **Catchment:** reverse traversal finds cells draining to the explicit outlet.
- **Runoff:** `S = 25400/CN − 254` in mm; `Ia = 0.2S`; runoff `Q = (P−Ia)² / (P+0.8S)` when `P > Ia`, otherwise zero.
- **Volume:** `Q / 1000 × catchment area in m²`. No peak discharge or hydrograph is inferred from that volume.

Outputs: conditioned DEM, contributing-cell counts, binary catchment, event-runoff raster, JSON assumptions/report and a preview. Tests check a known sink spill elevation, flat drainage without cycles, diagonal distance, SCS boundary cases and volume consistency.

## DEM validation

`dem_metrics(predicted, surveyed)` computes RMSE, MAE and signed bias from paired elevations. Compare candidates on one selection subset, then evaluate the selected DEM on independent holdout points. Preserve survey benchmarks and vertical datums. The committed example follows that split using synthetic paired samples; it does not select an actual satellite DEM or preserve/merge survey elevations into a surface.

The real-data comparison command accepts a paired CSV with `survey_m`, `split` (`selection` or `holdout`) and candidate columns such as `copernicus_m,aw3d_m`. Include at least three samples per split; use independently surveyed, spatially representative holdout points. It selects on selection RMSE and reports both splits without using holdout to choose a candidate:

```bash
python -m flood_lab compare --csv-path data/paired-elevations.csv --output comparison.json
```

## Scientific boundaries

The current run uses spatially uniform CN and rainfall. It has no calibrated loss model, channel routing, rainfall frequency analysis, return period, hydraulic solver or independent flood extent/depth validation. Open raster boundaries and depression filling can change delineation. Inspect the maps and fill depths. For real flood engineering, this project can prepare screening inputs; HEC-RAS or another validated hydraulic model and observations are separate work.

Extend with public DEM provenance, independent survey points, spatial CN mapping and observed-event validation before describing it as a validated application.

See [development and provenance](DEVELOPMENT.md). Code and synthetic fixtures: MIT.

## Verification

8 automated tests passed locally on CPython 3.12 using the installable package.
The workflow above runs tests and the synthetic demo on Python 3.11 and 3.12.
Check the badge or Actions tab for the current remote result. All committed example
outputs use synthetic inputs; their scope and limitations are documented above.
