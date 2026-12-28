import csv
from pathlib import Path
import numpy as np
import pytest
from flood_lab.events import direct_runoff, event_curve_number, find_storms, fit_curve_number
from flood_lab.terrain import scs_runoff


def test_storms_split_on_dry_gap_and_minimum_total():
    rain = np.zeros(200)
    rain[10:14] = 5     # 20 mm
    rain[30:32] = 2     # joins the first storm: gap under 24 h
    rain[100:102] = 3   # 6 mm, too small
    rain[150:155] = 4   # 20 mm
    assert find_storms(rain) == [(10, 32), (150, 155)]
    assert find_storms(np.zeros(50)) == []


def test_direct_runoff_is_flow_above_straight_baseline():
    flow = 1+np.arange(11)*.1
    flow[4:7] += [1, 3, 1]
    assert direct_runoff(flow, 0, 10) == pytest.approx(5)
    assert direct_runoff(np.linspace(3, 1, 20), 0, 19) == pytest.approx(0)


def test_event_curve_number_inverts_scs_runoff():
    for cn in (55., 75., 92.):
        assert float(event_curve_number(90, scs_runoff(90, cn))) == pytest.approx(cn)
    with pytest.raises(ValueError):
        event_curve_number(10, 11)


def test_fit_recovers_known_curve_number():
    rain = np.array([20., 40., 60., 80., 100.])
    assert fit_curve_number(rain, scs_runoff(rain, 78.3)) == pytest.approx(78.3)
    assert fit_curve_number(rain, scs_runoff(rain, 60, .05), .05) == pytest.approx(60)


def test_real_storms_wet_starts_need_higher_curve_number():
    path = Path(__file__).parents[1] / "examples/runoff/events.csv"
    with open(path, newline="") as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 301
    for gauge in {r["gauge"] for r in rows}:
        p, q, start = np.array([[float(r[k]) for k in ("rain_mm", "runoff_mm", "start_flow_mm_per_day")]
                                for r in rows if r["gauge"] == gauge]).T
        wet = start > np.median(start)
        assert fit_curve_number(p[wet], q[wet]) > fit_curve_number(p[~wet], q[~wet]) + 5
