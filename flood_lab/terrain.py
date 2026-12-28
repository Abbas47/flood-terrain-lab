from collections import deque
from pathlib import Path
import heapq
import json
import numpy as np
import rasterio

NEIGHBORS = [(dy, dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1) if dy or dx]


def priority_fill(dem):
    """Priority-flood depression filling; parent links resolve flats toward an open boundary.

    NaN marks nodata. Water may leave the grid at the raster edge and next to nodata.
    Cells inside a depression go through a plain queue instead of the heap, which gives
    the same filled surface faster (Barnes and others, 2014).
    """
    dem = np.asarray(dem, dtype=float)
    if dem.ndim != 2 or min(dem.shape) < 2 or np.isinf(dem).any() or np.isnan(dem).all():
        raise ValueError("DEM must be a 2D grid at least 2x2 with finite elevations (NaN = nodata)")
    h, w = dem.shape
    # A one-cell border of nodata removes all bounds checks from the loop.
    padded = np.pad(dem, 1, constant_values=np.nan)
    missing = np.isnan(padded)
    near_missing = np.zeros_like(missing)
    for dy, dx in NEIGHBORS:
        near_missing |= np.roll(missing, (dy, dx), axis=(0, 1))
    z = padded.ravel().tolist()
    seen = bytearray(missing.ravel().astype(np.uint8).tobytes())
    parent = [-1]*len(z)
    offsets = [dy*(w+2)+dx for dy, dx in NEIGHBORS]
    heap = [(z[i], i) for i in np.flatnonzero(near_missing.ravel() & ~missing.ravel()).tolist()]
    for _, i in heap:
        seen[i] = 1
    heapq.heapify(heap)
    pit = deque()
    push, pop = heapq.heappush, heapq.heappop
    while heap or pit:
        node = pit.popleft() if pit else pop(heap)[1]
        level = z[node]
        for offset in offsets:
            j = node+offset
            if not seen[j]:
                seen[j] = 1
                parent[j] = node
                if z[j] <= level:
                    z[j] = level
                    pit.append(j)
                else:
                    push(heap, (z[j], j))
    filled = np.array(z).reshape(padded.shape)[1:-1, 1:-1]
    link = np.array(parent, dtype=np.int64).reshape(padded.shape)[1:-1, 1:-1]
    y, x = np.divmod(link, w+2)
    return filled, np.where(link >= 0, (y-1)*w+x-1, -1).ravel()


def flow_receivers(filled, parent, dx=1., dy=1.):
    """Steepest D8 descent; flats use the acyclic priority-flood parent tree."""
    if dx <= 0 or dy <= 0:
        raise ValueError("Cell dimensions must be positive")
    h, w = filled.shape
    padded = np.pad(filled, 1, constant_values=np.nan)
    index = np.arange(h*w).reshape(h, w)
    receiver = np.asarray(parent).reshape(h, w).copy()
    best = np.zeros((h, w))
    for oy, ox in NEIGHBORS:
        neighbour = padded[1+oy:h+1+oy, 1+ox:w+1+ox]
        slope = (filled-neighbour)/np.hypot(ox*dx, oy*dy)
        steeper = slope > best  # False wherever either cell is nodata
        best[steeper] = slope[steeper]
        receiver[steeper] = (index+oy*w+ox)[steeper]
    return receiver.ravel()


def accumulation(receiver):
    """Contributing cells including the cell itself, peeled from ridges to outlets."""
    receiver = np.asarray(receiver)
    n = len(receiver)
    indegree = np.bincount(receiver[receiver >= 0], minlength=n)
    counts = np.ones(n, dtype=np.int64)
    front = np.flatnonzero(indegree == 0)
    processed = 0
    while front.size:
        processed += front.size
        front = front[receiver[front] >= 0]
        target = receiver[front]
        np.add.at(counts, target, counts[front])
        np.subtract.at(indegree, target, 1)
        target = np.unique(target)
        front = target[indegree[target] == 0]
    if processed != n:
        raise ValueError("Flow graph contains a cycle")
    return counts


def catchment(receiver, outlet):
    """Cells whose flow path reaches the outlet, found by repeated path doubling."""
    receiver = np.asarray(receiver)
    n = len(receiver)
    if not 0 <= outlet < n:
        raise ValueError("Outlet outside grid")
    jump = np.where(receiver >= 0, receiver, np.arange(n))
    jump[outlet] = outlet
    while True:
        further = jump[jump]
        if np.array_equal(further, jump):
            return jump == outlet
        jump = further


def snap_outlet(accum, row, col, cells):
    """Move an outlet to the largest accumulation within `cells` rows/columns of it."""
    if cells < 0:
        raise ValueError("Snap distance must be nonnegative")
    top, left = max(0, row-cells), max(0, col-cells)
    window = accum[top:row+cells+1, left:col+cells+1]
    r, c = np.unravel_index(int(np.argmax(window)), window.shape)
    return top+int(r), left+int(c)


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


def run(dem, output, outlet_row, outlet_col, rainfall_mm=None, curve_number=None, snap_cells=0, synthetic=False):
    if (rainfall_mm is None) != (curve_number is None):
        raise ValueError("Give both rainfall and curve number, or neither for terrain only")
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
        grid = grid.astype(float).filled(np.nan)
        profile = src.profile.copy()
        pixel_width, pixel_height = abs(src.transform.a), abs(src.transform.e)
        transform = src.transform
    h, w = grid.shape
    if not (0 <= outlet_row < h and 0 <= outlet_col < w):
        raise ValueError("Outlet row/column outside raster")
    nodata = np.isnan(grid)
    filled, parent = priority_fill(grid)
    receivers = flow_receivers(filled, parent, pixel_width, pixel_height)
    accum = accumulation(receivers).reshape(grid.shape)
    requested = [outlet_row, outlet_col]
    outlet_row, outlet_col = snap_outlet(np.where(nodata, 0, accum), outlet_row, outlet_col, snap_cells)
    if nodata[outlet_row, outlet_col]:
        raise ValueError("Outlet is on a nodata cell")
    x, y = rasterio.transform.xy(transform, outlet_row, outlet_col)
    mask = catchment(receivers, outlet_row*w+outlet_col).reshape(grid.shape)
    area_m2 = float(mask.sum()*pixel_width*pixel_height)
    # Cells that touch the grid edge or nodata: beyond them the catchment may continue unseen.
    padded = np.pad(nodata, 1, constant_values=True)
    open_edge = np.zeros_like(mask)
    for oy, ox in NEIGHBORS:
        open_edge |= padded[1+oy:h+1+oy, 1+ox:w+1+ox]
    boundary_cells = int((mask & open_edge).sum())
    outputs = {"filled_dem": filled.astype("float32"),
               "accumulation_cells": np.where(nodata, np.nan, accum).astype("float32"),
               "catchment": np.where(nodata, np.nan, mask).astype("float32")}
    runoff = {}
    if rainfall_mm is not None:
        runoff_mm = float(scs_runoff(rainfall_mm, curve_number))
        outputs["event_runoff_mm"] = np.where(mask, runoff_mm, np.nan).astype("float32")
        runoff = {"rainfall_mm": rainfall_mm, "uniform_curve_number": curve_number,
                  "initial_abstraction_ratio": .2, "event_runoff_mm": runoff_mm,
                  "event_runoff_volume_m3": runoff_mm/1000*area_m2}
    profile.update(driver="GTiff", dtype="float32", count=1, nodata=np.nan, compress="deflate")
    for name, array in outputs.items():
        with rasterio.open(out / f"{name}.tif", "w", **profile) as dst:
            dst.write(array, 1)
    report = {"synthetic": synthetic, "dem": str(dem), "crs": profile["crs"].to_string(),
              "vertical_units_assumed": "metres; vertical datum not verified",
              "outlet": {"row": outlet_row, "col": outlet_col, "x": x, "y": y,
                         "requested_row_col": requested, "snap_cells": snap_cells},
              "nodata_cells": int(nodata.sum()), "catchment_cells_on_open_boundary": boundary_cells,
              "catchment_cells": int(mask.sum()), "catchment_area_km2": area_m2/1e6,
              **runoff,
              "max_depression_fill_m": float(np.nanmax(filled-grid)),
              "limitations": ["Screening only; no hydraulic inundation, flood depth, design flood or return period",
                              "Uniform CN and rainfall; no calibration or independent flood validation",
                              "D8 routes one receiver per cell; raster edges and nodata are open drainage boundaries",
                              "If catchment_cells_on_open_boundary is above zero the catchment may be cut off",
                              "Depression filling can remove real storage; inspect conditioning before use",
                              "Snapping picks the largest accumulation nearby, which can be the wrong stream; inspect the map",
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
    fig.suptitle("SYNTHETIC terrain: runoff screening, not inundation" if synthetic else "Terrain and runoff screening")
    fig.tight_layout()
    fig.savefig(out / "preview.png", dpi=140)
    plt.close(fig)


def carved_terrain(size=96, cell=30., steps=60, seed=47):
    """Synthetic branching valleys: steady uplift carved by stream-power erosion (n=1, m=0.5).

    The raster edge is held at base level. Implicit update after Braun and Willett (2013).
    """
    rng = np.random.default_rng(seed)
    z = rng.uniform(0, 1, (size, size))
    edge = np.ones_like(z, dtype=bool)
    edge[1:-1, 1:-1] = False
    z[edge] = 0
    index = np.arange(size*size).reshape(size, size)
    for _ in range(steps):
        filled, parent = priority_fill(z)
        receiver = flow_receivers(filled, parent, cell, cell)
        area = accumulation(receiver)*cell**2
        ry, rx = np.divmod(np.maximum(receiver, 0), size)
        length = np.hypot(ry-index.ravel()//size, rx-index.ravel() % size)*cell
        level = np.where(edge, 0, filled+4.).ravel()
        factor = np.where(receiver >= 0, .055*np.sqrt(area)/np.maximum(length, cell), 0)
        # Update each cell after the cell it drains to.
        order, reached = [], np.flatnonzero(receiver < 0)
        donors = np.argsort(receiver, kind="stable")
        start = np.searchsorted(receiver[donors], np.arange(size*size+1))
        while len(reached):
            order.append(reached)
            reached = np.concatenate([donors[start[i]:start[i+1]] for i in reached])
        for cells in order[1:]:
            level[cells] = (level[cells]+factor[cells]*level[receiver[cells]])/(1+factor[cells])
        z = level.reshape(size, size)
        z[edge] = 0
    return z


def demo(output="demo-output"):
    out = Path(output)
    if (out / "report.json").exists():
        raise FileExistsError("Choose a fresh output directory")
    out.mkdir(parents=True, exist_ok=True)
    grid = 300+carved_terrain()
    size = len(grid)
    filled, parent = priority_fill(grid)
    accum = accumulation(flow_receivers(filled, parent, 30, 30)).reshape(grid.shape)
    inner = np.zeros_like(accum)
    inner[2:-2, 2:-2] = accum[2:-2, 2:-2]
    row, col = map(int, np.unravel_index(inner.argmax(), inner.shape))  # largest stream near the edge
    basin = catchment(flow_receivers(filled, parent, 30, 30), row*size+col).reshape(grid.shape)
    # Dig a closed depression on a side valley inside the catchment, for the filling step to remove.
    candidates = np.where(basin & (accum > 40) & (accum < 120), grid, -np.inf)
    py, px = np.unravel_index(int(candidates.argmax()), grid.shape)
    grid[py-1:py+2, px-1:px+2] -= 12
    grid = grid.astype("float32")
    dem = out / "synthetic_dem.tif"
    with rasterio.open(dem, "w", driver="GTiff", height=size, width=size, count=1, dtype="float32",
            crs="EPSG:32643", transform=rasterio.transform.from_origin(500000, 2500000, 30, 30)) as dst:
        dst.write(grid, 1)
    report = run(dem, out, row, col, 100., 75., synthetic=True)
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
