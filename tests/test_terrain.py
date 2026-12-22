import numpy as np
import pytest
from flood_lab.terrain import priority_fill, flow_receivers, accumulation, catchment, scs_runoff, dem_metrics, demo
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
