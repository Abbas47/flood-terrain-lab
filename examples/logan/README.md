# Case study: Logan River, Utah

A check of the terrain part of the code on a real DEM. No rainfall, runoff or flooding is modelled here.

![Logan River catchment](map.png)

## Data

- **DEM:** `Input/Base/logan.tif` from [TauDEM-Test-Data](https://github.com/dtarb/TauDEM-Test-Data), commit `fe776f4`. 1660 x 985 cells of 30 m, EPSG:26912, 27,364 nodata cells. The repository gives no source or licence for it. It matches the DEM described in [the Logan River exercise by the TauDEM author](https://hydrology.usu.edu/dtarb/giswr/2005/LoganRiverExercise.htm): USGS National Elevation Dataset, projected to UTM zone 12 at 30 m with cubic interpolation. The USGS states that [these elevation products are public domain](https://catalog.data.gov/dataset/usgs-1-arc-second-digital-elevation-model-6b98d). The link between this exact file and that description is an inference, so the DEM is downloaded rather than copied here.
- **Reference grids:** the filled DEM and D8 directions computed by [TauDEM](https://github.com/dtarb/TauDEM), from the same repository.
- **Gauge:** [USGS 10109000](https://waterdata.usgs.gov/monitoring-location/10109000/), Logan River above State Dam, near Logan. Published drainage area 214 mi² (554.3 km²).

The gauge coordinate falls on the river in the DEM. It was allowed to snap by one cell and moved 30 m.

## Results

| Check | Result |
| --- | --- |
| Delineated area | 558.5 km², +0.8% against the USGS |
| Catchment cells on the grid edge or nodata | 0, so the catchment is not cut off |
| Filled surface against TauDEM | identical |
| Flow direction against TauDEM, sloping cells | 99.94% the same |
| Flow direction against TauDEM, flat cells (1.3% of the grid) | 48% the same |
| Catchment against TauDEM | identical, 620,550 cells |

The two references test different things. The USGS area is a published figure that was not taken from this code or from TauDEM. TauDEM used the same DEM, so it checks the algorithm, not the terrain. Flat areas have no single correct direction, and the two programs resolve them differently.

## What the comparison does not show: Peter Sinks

Depression filling assumes that every hollow overflows. Three deep hollows in the upper catchment were filled:

| Fill depth | Location | Area draining into it |
| --- | --- | --- |
| 61 m | 41.9126 N, 111.5190 W | 4.3 km² |
| 50 m | 41.9471 N, 111.4849 W | 13.2 km² |
| 25 m | 41.9263 N, 111.4815 W | 8.7 km² |

The deepest is [Peter Sinks](https://en.wikipedia.org/wiki/Peter_Sinks), a natural limestone sinkhole. It is a real closed basin, not a DEM error, and water there may leave underground. The other two were not checked against a map. Filling sends all of this area to the river overland. An event-runoff estimate for this catchment should decide what to do with such basins first.

A good match in total area does not reveal this, because these basins are a small part of 558 km².

## Why the outlet needs care

Moving the gauge by one cell in each of the eight directions gives less than 0.1 km² in six cases and about 558 km² in two. With `--snap-cells 2`, all eight give 558.5 km².

## Reproduce

```bash
pip install -e .
git clone --filter=blob:none --no-checkout https://github.com/dtarb/TauDEM-Test-Data
cd TauDEM-Test-Data
git sparse-checkout set --no-cone /Input/Base/logan.tif \
    /ReferenceResult/Base/loganfel.tif /ReferenceResult/Base/loganp.tif
git checkout fe776f43b63cb8161d58c4b95240f0f409208f1d
cd ..
python scripts/logan_case_study.py --data TauDEM-Test-Data --output logan-output
```

All figures above are in [summary.json](summary.json).
