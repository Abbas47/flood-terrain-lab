import numpy as np
import pytest
import rasterio
from flood_lab.terrain import (priority_fill, flow_receivers, accumulation, catchment, scs_runoff, dem_metrics,
                               demo, run, snap_outlet)
from flood_lab.comparison import compare


def test_sink_filled_to_spill_height():
    dem = np.array([[5., 5., 5.], [5., 1., 5.], [5., 4., 5.]])
    filled, _ = priority_fill(dem)
    assert filled[1, 1] == 4


def test_flat_routes_without_cycles_and_conserves_cells():
    grid = np.ones((8, 8))
    filled, parent = priority_fill(grid)
    rec = flow_receivers(filled, parent)
    acc = accumulation(rec)
    assert acc[rec == -1].sum() == grid.size
    for outlet in np.flatnonzero(rec == -1):
        assert catchment(rec, outlet).sum() == acc[outlet]


def test_d8_diagonal_uses_distance():
    grid = np.array([[10., 8., 10.], [8., 10., 7.5], [10., 10., 10.]])
    _, parent = priority_fill(grid)
    receiver = flow_receivers(grid, parent)
    assert receiver[4] == 5


def test_scs_known_value_and_boundary_conditions():
    assert float(scs_runoff(100, 75)) == pytest.approx(41.1371489)
    assert float(scs_runoff(0, 100)) == 0
    assert float(scs_runoff(80, 100)) == 80
    assert float(scs_runoff(1, 50)) == 0
    with pytest.raises(ValueError):
        scs_runoff(10, 0)


def test_demo_volume_matches_water_balance(tmp_path):
    r = demo(tmp_path)
    assert r["event_runoff_volume_m3"] == pytest.approx(r["event_runoff_mm"]*r["catchment_area_km2"]*1000)
    assert r["catchment_cells"] > 100


def test_dem_error_metrics():
    r = dem_metrics([2, 4], [1, 3])
    assert r["rmse_m"] == 1 and r["bias_m"] == 1


def test_dem_selection_does_not_leak_holdout(tmp_path):
    file = tmp_path / "samples.csv"
    file.write_text("survey_m,split,a_m,b_m\n" + "10,selection,10,12\n"*3 + "10,holdout,20,10\n"*3)
    r = compare(file, tmp_path / "comparison.json")
    assert r["chosen_on_selection_split"] == "a_m"
    assert r["candidates"]["a_m"]["holdout"]["rmse_m"] == 10


def test_random_terrains_conserve_contributing_area():
    rng = np.random.default_rng(12)
    for _ in range(20):
        grid = rng.integers(0, 20, (12, 12)).astype(float)
        filled, parent = priority_fill(grid)
        rec = flow_receivers(filled, parent, 10, 30)
        acc = accumulation(rec)
        assert acc[rec == -1].sum() == grid.size
        assert np.all(filled >= grid)


def test_nodata_is_an_open_boundary():
    dem = np.full((7, 7), 10.)
    dem[3, 3] = 1.
    assert priority_fill(dem)[0][3, 3] == 10
    dem[3, 4] = np.nan  # water can now leave through the gap
    filled, parent = priority_fill(dem)
    assert filled[3, 3] == 1 and np.isnan(filled[3, 4])
    receiver = flow_receivers(filled, parent)
    assert receiver[3*7+3] == -1 and not np.any(receiver == 3*7+4)


def test_snap_moves_to_largest_accumulation_in_window():
    accum = np.ones((9, 9))
    accum[4, 6], accum[0, 0] = 50, 99
    assert snap_outlet(accum, 4, 4, 0) == (4, 4)
    assert snap_outlet(accum, 4, 4, 2) == (4, 6)
    assert snap_outlet(accum, 1, 1, 3) == (0, 0)


def test_demo_has_branching_catchment_and_filled_pit(tmp_path):
    r = demo(tmp_path)
    assert r["max_depression_fill_m"] > 5
    with rasterio.open(tmp_path / "catchment.tif") as src:
        mask = src.read(1) == 1
    rows, cols = np.nonzero(mask)
    assert min(np.ptp(rows), np.ptp(cols)) > 20  # a basin, not a thin strip
    with rasterio.open(tmp_path / "accumulation_cells.tif") as src:
        channels = mask & (src.read(1) > 50)
    # Channel cells fed by two or more channel cells are junctions.
    with rasterio.open(tmp_path / "filled_dem.tif") as src:
        filled = src.read(1).astype(float)
    receiver = flow_receivers(filled, priority_fill(filled)[1], 30, 30)
    inflow = np.bincount(receiver[channels.ravel()], minlength=mask.size)
    assert np.sum((inflow >= 2) & channels.ravel()) >= 3


def test_run_with_nodata_and_without_runoff(tmp_path):
    dem = np.add.outer(np.arange(20.), np.abs(np.arange(15.)-7))[::-1].astype("float32")
    dem[:2, :3] = -9999
    path = tmp_path / "dem.tif"
    with rasterio.open(path, "w", driver="GTiff", height=20, width=15, count=1, dtype="float32", nodata=-9999,
                       crs="EPSG:32643", transform=rasterio.transform.from_origin(0, 1000, 10, 10)) as dst:
        dst.write(dem, 1)
    r = run(path, tmp_path / "out", 15, 8, snap_cells=1)
    assert r["outlet"]["col"] == 7 and r["nodata_cells"] == 6
    assert r["catchment_cells_on_open_boundary"] > 0  # this valley reaches the top edge
    assert "event_runoff_mm" not in r
    with pytest.raises(ValueError):
        run(path, tmp_path / "bad", 0, 0)
    with pytest.raises(ValueError):
        run(path, tmp_path / "bad2", 15, 7, rainfall_mm=50)
