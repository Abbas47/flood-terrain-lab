from collections import deque
from pathlib import Path
import heapq
import json
import numpy as np
import rasterio

NEIGHBORS = [(dy, dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1) if dy or dx]


def priority_fill(dem):
    """Priority-flood depression filling; parent links resolve flats toward an edge."""
    dem = np.asarray(dem, dtype=float)
    if dem.ndim != 2 or min(dem.shape) < 2 or not np.isfinite(dem).all():
        raise ValueError("DEM must be a finite 2D grid at least 2x2; crop/fill nodata explicitly")
    h, w = dem.shape
    filled = dem.copy()
    seen = np.zeros(dem.shape, dtype=bool)
    parent = np.full(dem.size, -1, dtype=np.int64)
    heap = []
    for y in range(h):
        for x in range(w):
            if y in (0, h-1) or x in (0, w-1):
                seen[y, x] = True
                heapq.heappush(heap, (filled[y, x], y*w+x))
    while heap:
        elevation, node = heapq.heappop(heap)
        y, x = divmod(node, w)
        for dy, dx in NEIGHBORS:
            yy, xx = y+dy, x+dx
            if 0 <= yy < h and 0 <= xx < w and not seen[yy, xx]:
                seen[yy, xx] = True
                filled[yy, xx] = max(elevation, dem[yy, xx])
                parent[yy*w+xx] = node
                heapq.heappush(heap, (filled[yy, xx], yy*w+xx))
    return filled, parent


def flow_receivers(filled, parent, dx=1., dy=1.):
    """Steepest D8 descent; flats use the acyclic priority-flood parent tree."""
    if dx <= 0 or dy <= 0:
        raise ValueError("Cell dimensions must be positive")
    h, w = filled.shape
    receiver = parent.copy()
    for y in range(h):
        for x in range(w):
            best = 0.
            for oy, ox in NEIGHBORS:
                yy, xx = y+oy, x+ox
                if 0 <= yy < h and 0 <= xx < w:
                    slope = (filled[y, x]-filled[yy, xx])/np.hypot(ox*dx, oy*dy)
                    if slope > best:
                        best = slope
                        receiver[y*w+x] = yy*w+xx
    return receiver


def accumulation(receiver):
    receiver = np.asarray(receiver)
    n = len(receiver)
    indegree = np.zeros(n, dtype=np.int64)
    for dest in receiver:
        if dest >= 0:
            indegree[dest] += 1
    queue = deque(np.flatnonzero(indegree == 0))
    counts = np.ones(n, dtype=np.int64)
    processed = 0
    while queue:
        i = queue.popleft()
        processed += 1
        j = receiver[i]
        if j >= 0:
            counts[j] += counts[i]
            indegree[j] -= 1
            if indegree[j] == 0:
                queue.append(j)
    if processed != n:
        raise ValueError("Flow graph contains a cycle")
    return counts


def catchment(receiver, outlet):
    n = len(receiver)
    if not 0 <= outlet < n:
        raise ValueError("Outlet outside grid")
    upstream = [[] for _ in range(n)]
    for i, dest in enumerate(receiver):
        if dest >= 0:
            upstream[dest].append(i)
    mask = np.zeros(n, dtype=bool)
    mask[outlet] = True
    queue = deque([outlet])
    while queue:
        for i in upstream[queue.popleft()]:
            if not mask[i]:
                mask[i] = True
                queue.append(i)
    return mask


def scs_runoff(rainfall_mm, curve_number, initial_abstraction_ratio=.2):
    p, cn = np.broadcast_arrays(np.asarray(rainfall_mm, dtype=float), np.asarray(curve_number, dtype=float))
    if not np.isfinite(p).all() or not np.isfinite(cn).all() or np.any(p < 0) or np.any((cn <= 0) | (cn > 100)):
        raise ValueError("Rainfall must be nonnegative and 0 < CN <= 100, all finite")
    if not 0 <= initial_abstraction_ratio <= 1:
        raise ValueError("Initial abstraction ratio must be in [0,1]")
    s = 25400/cn-254
    effective = p-initial_abstraction_ratio*s
    q = np.zeros(p.shape, dtype=float)
    np.divide(effective**2, p+(1-initial_abstraction_ratio)*s, out=q, where=effective > 0)
    return q


def dem_metrics(predicted, surveyed):
    predicted, surveyed = np.asarray(predicted), np.asarray(surveyed)
    if predicted.shape != surveyed.shape or predicted.size == 0 or not np.isfinite(predicted-surveyed).all():
        raise ValueError("DEM and survey elevations must be paired finite arrays")
    error = predicted-surveyed
    return {"n": int(error.size), "rmse_m": float(np.sqrt(np.mean(error**2))),
            "mae_m": float(np.mean(np.abs(error))), "bias_m": float(error.mean())}


def run(dem, output, outlet_row, outlet_col, rainfall_mm, curve_number, synthetic=False):
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "report.json").exists():
        raise FileExistsError("Choose a fresh output directory")
    with rasterio.open(dem) as src:
        if src.crs is None or not src.crs.is_projected or src.crs.linear_units_factor[1] != 1:
            raise ValueError("DEM needs a projected CRS with metre horizontal units")
        if src.width*src.height > 4_000_000:
            raise ValueError("In-memory reference implementation supports <=4 million cells; crop the DEM")
        if src.transform.b or src.transform.d:
            raise ValueError("Use an axis-aligned raster")
        grid = src.read(1, masked=True)
        if np.ma.getmaskarray(grid).any():
            raise ValueError("Nodata found: supply an explicitly conditioned, complete DEM crop")
        grid = np.asarray(grid, dtype=float)
        profile = src.profile.copy()
        pixel_width, pixel_height = abs(src.transform.a), abs(src.transform.e)
        x, y = rasterio.transform.xy(src.transform, outlet_row, outlet_col)
    h, w = grid.shape
    if not (0 <= outlet_row < h and 0 <= outlet_col < w):
        raise ValueError("Outlet row/column outside raster")
    filled, parent = priority_fill(grid)
    receivers = flow_receivers(filled, parent, pixel_width, pixel_height)
    accum = accumulation(receivers).reshape(grid.shape)
    mask = catchment(receivers, outlet_row*w+outlet_col).reshape(grid.shape)
    runoff_mm = float(scs_runoff(rainfall_mm, curve_number))
    area_m2 = float(mask.sum()*pixel_width*pixel_height)
    outputs = {"filled_dem": filled.astype("float32"),
               "accumulation_cells": accum.astype("float32"), "catchment": mask.astype("float32"),
               "event_runoff_mm": np.where(mask, runoff_mm, np.nan).astype("float32")}
    profile.update(driver="GTiff", dtype="float32", count=1, nodata=np.nan, compress="deflate")
    for name, array in outputs.items():
        with rasterio.open(out / f"{name}.tif", "w", **profile) as dst:
            dst.write(array, 1)
    report = {"synthetic": synthetic, "dem": str(dem), "crs": profile["crs"].to_string(),
              "vertical_units_assumed": "metres; vertical datum not verified",
              "outlet": {"row": outlet_row, "col": outlet_col, "x": x, "y": y},
              "catchment_cells": int(mask.sum()), "catchment_area_km2": area_m2/1e6,
              "rainfall_mm": rainfall_mm, "uniform_curve_number": curve_number,
              "initial_abstraction_ratio": .2, "event_runoff_mm": runoff_mm,
              "event_runoff_volume_m3": runoff_mm/1000*area_m2,
              "max_depression_fill_m": float(np.max(filled-grid)),
              "limitations": ["Screening only; no hydraulic inundation, flood depth, design flood or return period",
                              "Uniform CN and rainfall; no calibration or independent flood validation",
                              "D8 routes one receiver per cell; raster edges are open drainage boundaries",
                              "Depression filling can remove real storage; inspect conditioning before use",
                              "Outlet is explicit, not snapped; inspect the catchment map",
                              "Entire raster and flow graph held in memory"]}
    (out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    plot(grid, mask, accum, outlet_row, outlet_col, out, synthetic)
    return report


def plot(grid, mask, accum, row, col, out, synthetic):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    for ax, image, title, cmap in zip(axes, (grid, np.log1p(accum), mask),
        ("Elevation (m)", "log(1 + upstream cells)", "Delineated catchment"), ("terrain", "Blues", "Greens")):
        im = ax.imshow(image, cmap=cmap, **({"vmin": 0, "vmax": 1} if title == "Delineated catchment" else {}))
        ax.scatter([col], [row], color="red", marker="x")
        ax.set_title(title)
        ax.set_axis_off()
        fig.colorbar(im, ax=ax, shrink=.65, **({"ticks": [0, 1]} if title == "Delineated catchment" else {}))
    fig.suptitle("SYNTHETIC terrain — runoff screening, not inundation" if synthetic else "Terrain and runoff screening")
    fig.tight_layout()
    fig.savefig(out / "preview.png", dpi=140)
    plt.close(fig)


def demo(output="demo-output"):
    out = Path(output)
    if (out / "report.json").exists():
        raise FileExistsError("Choose a fresh output directory")
    out.mkdir(parents=True, exist_ok=True)
    y, x = np.mgrid[:64, :64]
    grid = (300 + (63-y)*1.2 + .035*(x-32)**2).astype("float32")
    grid[20:24, 30:34] -= 12
    dem = out / "synthetic_dem.tif"
    with rasterio.open(dem, "w", driver="GTiff", height=64, width=64, count=1, dtype="float32",
            crs="EPSG:32643", transform=rasterio.transform.from_origin(500000, 2500000, 30, 30)) as dst:
        dst.write(grid, 1)
    report = run(dem, out, 48, 32, 100., 75., synthetic=True)
    # Independent seeded sample split illustrates DEM evaluation, not field validation.
    rng = np.random.default_rng(47)
    truth = rng.uniform(100, 300, 60)
    candidates = {"candidate_A": truth+rng.normal(1, 1.5, 60),
                  "candidate_B": truth+rng.normal(4, 3, 60)}
    split = rng.permutation(60)
    training, holdout = split[:40], split[40:]
    comparison = {name: {"selection": dem_metrics(z[training], truth[training]),
                         "holdout": dem_metrics(z[holdout], truth[holdout])}
                  for name, z in candidates.items()}
    chosen = min(comparison, key=lambda name: comparison[name]["selection"]["rmse_m"])
    (out / "dem-comparison.json").write_text(json.dumps({"synthetic": True, "chosen_on_selection_split": chosen,
             "candidates": comparison, "note": "Illustrative independent synthetic survey; not sampled from the demo DEM"}, indent=2))
    return report
