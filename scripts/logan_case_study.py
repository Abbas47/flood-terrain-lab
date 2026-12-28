"""Real-DEM check: Logan River, Utah, against the USGS drainage area and TauDEM.

The DEM and the TauDEM reference grids come from the TauDEM test data repository
(they are not copied here). These commands fetch only the three files needed, about 25 MB:

  git clone --filter=blob:none --no-checkout https://github.com/dtarb/TauDEM-Test-Data
  cd TauDEM-Test-Data
  git sparse-checkout set --no-cone /Input/Base/logan.tif \
      /ReferenceResult/Base/loganfel.tif /ReferenceResult/Base/loganp.tif
  git checkout fe776f43b63cb8161d58c4b95240f0f409208f1d
  cd ..
  python scripts/logan_case_study.py --data TauDEM-Test-Data --output logan-output
"""
import argparse
import json
import time
from pathlib import Path
import numpy as np
import rasterio
from rasterio.warp import transform
from flood_lab.terrain import NEIGHBORS, accumulation, catchment, flow_receivers, priority_fill, run, snap_outlet

# USGS 10109000, Logan River above State Dam, near Logan, UT (NAD83)
GAUGE_LAT, GAUGE_LON = 41.74355, -111.7839806
USGS_AREA_KM2 = 214*2.589988
# TauDEM D8 codes: 1 = east, then counter-clockwise
TAUDEM = {1: (0, 1), 2: (-1, 1), 3: (-1, 0), 4: (-1, -1), 5: (0, -1), 6: (1, -1), 7: (1, 0), 8: (1, 1)}


def read(path):
    with rasterio.open(path) as src:
        return src.read(1, masked=True).astype(float).filled(np.nan)


def deepest_depressions(depth, receiver, count=3):
    """Deepest connected filled areas (over 5 m), with the area that drains into each."""
    h, w = depth.shape
    todo = depth > 0
    found = []
    for y, x in np.argwhere(depth > 5):
        if not todo[y, x]:
            continue
        todo[y, x] = False
        cells, queue = [], [(y, x)]
        while queue:
            cy, cx = queue.pop()
            cells.append(cy*w+cx)
            for oy, ox in NEIGHBORS:
                ny, nx = cy+oy, cx+ox
                if 0 <= ny < h and 0 <= nx < w and todo[ny, nx]:
                    todo[ny, nx] = False
                    queue.append((ny, nx))
        cells = np.array(cells)
        found.append((float(depth.ravel()[cells].max()), cells))
    result = []
    for fill, cells in sorted(found, key=lambda item: -item[0])[:count]:
        ends = receiver.copy()
        ends[cells] = -1  # stop at the pond, then collect everything that reaches it
        jump = np.where(ends >= 0, ends, np.arange(h*w))
        while not np.array_equal(jump[jump], jump):
            jump = jump[jump]
        pond = np.zeros(h*w, dtype=bool)
        pond[cells] = True
        result.append((fill, cells, int(pond[jump].sum()), int(cells[np.argmax(depth.ravel()[cells])])))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    dem_path, reference = a.data / "Input/Base/logan.tif", a.data / "ReferenceResult/Base"
    with rasterio.open(dem_path) as src:
        x, y = transform("EPSG:4269", src.crs, [GAUGE_LON], [GAUGE_LAT])
        row, col = src.index(x[0], y[0])
        dx, dy, crs = src.transform.a, -src.transform.e, src.crs.to_string()
    report = run(dem_path, a.output / "run", row, col, snap_cells=1)  # terrain only, public command path
    dem = read(dem_path)
    h, w = dem.shape
    start = time.perf_counter()
    filled, parent = priority_fill(dem)
    receiver = flow_receivers(filled, parent, dx, dy)
    accum = accumulation(receiver).reshape(h, w)
    seconds = time.perf_counter()-start
    km2 = dx*dy/1e6
    valid = np.where(np.isnan(dem), 0, accum)
    r, c = report["outlet"]["row"], report["outlet"]["col"]
    ours = catchment(receiver, r*w+c).reshape(h, w)

    # TauDEM reference: filled surface, D8 directions and the catchment they imply
    codes = read(reference / "loganp.tif")
    index = np.arange(h*w).reshape(h, w)
    theirs = np.full((h, w), -1)
    for code, (oy, ox) in TAUDEM.items():
        theirs[codes == code] = (index+oy*w+ox)[codes == code]
    routed = theirs >= 0
    same = receiver.reshape(h, w) == theirs
    padded = np.pad(filled, 1, constant_values=np.nan)
    sloping = np.zeros((h, w), dtype=bool)
    for oy, ox in NEIGHBORS:
        sloping |= padded[1+oy:h+1+oy, 1+ox:w+1+ox] < filled
    tau_mask = catchment(theirs.ravel(), r*w+c).reshape(h, w)

    # What if the gauge coordinate were one cell off?
    shifted = {name: [float(valid[snap_outlet(valid, row+oy, col+ox, cells)]*km2) for oy, ox in NEIGHBORS]
               for name, cells in (("no_snap", 0), ("snap_2_cells", 2))}
    area = float(ours.sum()*km2)
    depressions = []
    for fill, cells, draining, lowest in deepest_depressions(np.where(ours, filled-dem, 0), receiver):
        with rasterio.open(dem_path) as src:
            px, py = src.xy(*divmod(lowest, w))
            lon, lat = transform(src.crs, "EPSG:4269", [px], [py])
        depressions.append({"fill_depth_m": round(fill, 1), "lat": round(lat[0], 4), "lon": round(lon[0], 4),
                            "filled_area_km2": round(len(cells)*km2, 2), "draining_area_km2": round(draining*km2, 2)})
    summary = {
        "dem": {"file": "Input/Base/logan.tif", "crs": crs, "cell_m": dx, "shape": [h, w],
                "nodata_cells": report["nodata_cells"]},
        "gauge": {"usgs_id": "10109000", "lat": GAUGE_LAT, "lon": GAUGE_LON, "row_col": [row, col],
                  "snapped_row_col": [r, c]},
        "usgs_area_km2": round(USGS_AREA_KM2, 2), "delineated_area_km2": round(area, 2),
        "difference_percent": round(100*(area/USGS_AREA_KM2-1), 2),
        "catchment_cells_on_open_boundary": report["catchment_cells_on_open_boundary"],
        "taudem": {"max_filled_elevation_difference_m": float(np.nanmax(np.abs(filled-read(reference / "loganfel.tif")))),
                   "same_direction_sloping_cells": float(same[routed & sloping].mean()),
                   "same_direction_flat_cells": float(same[routed & ~sloping].mean()),
                   "flat_share_of_cells": float((routed & ~sloping).sum()/routed.sum()),
                   "catchment_intersection_over_union": float((ours & tau_mask).sum()/(ours | tau_mask).sum()),
                   "cells_differing": int((ours ^ tau_mask).sum())},
        "gauge_shifted_by_one_cell_area_km2": {k: [round(v, 2) for v in values] for k, values in shifted.items()},
        "depressions_in_catchment": {"cells_raised_percent": float(100*(filled > dem)[ours].mean()),
                                     "deepest": depressions},
        "routing_seconds": round(seconds, 1)}
    (a.output / "summary.json").write_text(json.dumps(summary, indent=2))
    plot_map(dem, accum, ours, row, col, dx, summary, a.output / "map.png")
    print(json.dumps(summary, indent=2))


def plot_map(dem, accum, mask, row, col, cell, summary, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    from matplotlib.lines import Line2D
    fig, ax = plt.subplots(figsize=(6.4, 9), layout="constrained")
    extent = (0, dem.shape[1]*cell/1000, dem.shape[0]*cell/1000, 0)
    ground = np.where(np.isnan(dem), np.nanmin(dem), dem)
    ax.imshow(LightSource(315, 45).hillshade(ground, vert_exag=1.5, dx=cell, dy=cell), cmap="gray", extent=extent, alpha=.55)
    im = ax.imshow(np.where(mask, dem, np.nan), cmap="terrain", extent=extent, alpha=.55, vmin=1000, vmax=3100)
    r, c = np.nonzero(mask & (accum*cell**2/1e6 > 3))
    ax.scatter((c+.5)*cell/1000, (r+.5)*cell/1000, s=np.clip(np.sqrt(accum[r, c]*cell**2/1e6)/5, .4, 5), c="#0b4f9c", lw=0)
    ax.contour((np.arange(dem.shape[1])+.5)*cell/1000, (np.arange(dem.shape[0])+.5)*cell/1000, mask, [.5],
               colors="crimson", linewidths=1.3)
    ax.plot((col+.5)*cell/1000, (row+.5)*cell/1000, "k^", ms=10, mec="white")
    ax.legend(handles=[Line2D([], [], color="crimson", label="Delineated catchment"),
                       Line2D([], [], color="#0b4f9c", label="Channels draining over 3 km²"),
                       Line2D([], [], marker="^", color="k", ls="", ms=9, label="USGS gauge 10109000")], loc="lower right")
    ax.set(xlabel="km", ylabel="km", title="Logan River, Utah, from a 30 m DEM\n"
           f"Delineated {summary['delineated_area_km2']:.1f} km², USGS {summary['usgs_area_km2']:.1f} km² "
           f"({summary['difference_percent']:+.1f}%)")
    fig.colorbar(im, ax=ax, shrink=.5, label="Elevation (m)")
    fig.savefig(path, dpi=120)
    plt.close(fig)


if __name__ == "__main__":
    main()
