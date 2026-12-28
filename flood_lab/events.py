"""Rainfall-runoff events from hourly series, and curve numbers from observed events."""
import numpy as np
from .terrain import scs_runoff


def find_storms(rain, min_total=10., dry_hours=24, wet_rate=.1):
    """Return (start, end) hour indices of storms separated by `dry_hours` below `wet_rate` mm/h."""
    rain = np.asarray(rain, dtype=float)
    wet = np.flatnonzero(rain >= wet_rate)
    if not wet.size:
        return []
    groups = np.split(wet, np.flatnonzero(np.diff(wet) > dry_hours)+1)
    return [(int(g[0]), int(g[-1])+1) for g in groups if rain[g[0]:g[-1]+1].sum() >= min_total]


def direct_runoff(flow, start, end):
    """Flow above a straight line from the value at `start` to the value at `end` (same depth unit)."""
    q = np.asarray(flow, dtype=float)[start:end+1]
    base = np.linspace(q[0], q[-1], len(q))
    return float(np.clip(q-base, 0, None).sum())


def event_curve_number(rainfall_mm, runoff_mm):
    """Curve number that reproduces one observed event exactly, with Ia = 0.2 S."""
    p, q = np.broadcast_arrays(np.asarray(rainfall_mm, dtype=float), np.asarray(runoff_mm, dtype=float))
    if np.any(p <= 0) or np.any(q < 0) or np.any(q > p):
        raise ValueError("Need rainfall > 0 and 0 <= runoff <= rainfall")
    s = 5*(p+2*q-np.sqrt(4*q**2+5*p*q))
    return 25400/(s+254)


def fit_curve_number(rainfall_mm, runoff_mm, ratio=.2):
    """Curve number with the smallest squared runoff error over all events (0.1 steps)."""
    grid = np.linspace(20, 100, 801)
    p, q = np.asarray(rainfall_mm, dtype=float), np.asarray(runoff_mm, dtype=float)
    error = [np.sum((scs_runoff(p, cn, ratio)-q)**2) for cn in grid]
    return float(round(grid[int(np.argmin(error))], 1))
