"""Compare the SCS curve number method with observed storms in four US catchments.

Uses the hourly CAMELS sample (USGS streamflow, NLDAS rainfall, 2000-2002) that NeuralHydrology
keeps as test data. Fetch only that folder, about 15 MB, then run:

  pip install -e '.[case]'
  git clone --filter=blob:none --no-checkout https://github.com/neuralhydrology/neuralhydrology
  cd neuralhydrology
  git sparse-checkout set --no-cone /LICENSE /test/test_data/camels_us/
  git checkout ab4df047c3562825dcecabcba4ecde19cf644eca
  cd ..
  python scripts/camels_runoff_check.py --data neuralhydrology/test/test_data/camels_us --output runoff-output
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr
from flood_lab.events import direct_runoff, event_curve_number, find_storms, fit_curve_number
from flood_lab.terrain import scs_runoff

CATCHMENTS = {"02064000": ("Falling River, VA", 427.77), "01547700": ("Marsh Creek, PA", 113.54),
              "01022500": ("Narraguagus River, ME", 573.60), "03015500": ("Brokenstraw Creek, PA", 784.85)}


def storms(folder, gauge, area_km2):
    data = xr.open_dataset(folder / "hourly/usgs-streamflow-nldas_hourly.nc").sel(basin=gauge)
    rain, flow, air = (data[k].values.astype(float) for k in ("total_precipitation", "qobs_mm_per_hour", "temperature"))
    time = pd.to_datetime(data.date.values)
    daily = pd.read_csv(next((folder / "basin_mean_forcing/daymet").glob(f"{gauge}_*")), skiprows=3, sep=r"\s+")
    daily.index = pd.to_datetime(dict(year=daily.Year, month=daily.Mnth, day=daily.Day))
    recession = round(24*.83*area_km2**.2)  # hours until direct runoff ends, Linsley's rule
    found = find_storms(rain)
    rows, skipped = [], {"record edge": 0, "flow gap": 0, "snow or cold": 0}
    for i, (start, stop) in enumerate(found):
        end = min([stop+recession]+[s for s, _ in found[i+1:i+2]])
        if start < 120 or end >= len(rain):
            skipped["record edge"] += 1
        elif np.isnan(flow[start:end+1]).any():
            skipped["flow gap"] += 1
        elif daily["swe(mm)"].loc[time[start]-pd.Timedelta("5D"):time[end]].max() > 0 or air[start:stop].mean() < 2:
            skipped["snow or cold"] += 1
        else:
            rows.append(dict(gauge=gauge, start=time[start], hours=stop-start, rain_mm=rain[start:stop].sum(),
                             daymet_rain_mm=daily["prcp(mm/day)"].loc[time[start].normalize():time[stop-1].normalize()].sum(),
                             start_flow_mm_per_day=24*flow[start], runoff_mm=direct_runoff(flow, start, end)))
    table = pd.DataFrame(rows)
    numbers = table.select_dtypes("float").columns
    table[numbers] = table[numbers].round(3)
    return table, len(found), skipped


def evaluate(events):
    """Two-fold test: fit on alternate storms, predict the others, then swap."""
    p, q, wet = (events[k].to_numpy() for k in ("rain_mm", "runoff_mm", "start_flow_mm_per_day"))
    fold = np.arange(len(p)) % 2
    names = ("mean_runoff", "constant_coefficient", "curve_number", "curve_number_ia_0.05", "curve_number_wet_dry")
    predicted = {k: np.empty(len(p)) for k in names}
    for f in (0, 1):
        a, b = fold != f, fold == f
        predicted["mean_runoff"][b] = q[a].mean()
        predicted["constant_coefficient"][b] = p[b]*np.sum(p[a]*q[a])/np.sum(p[a]**2)
        predicted["curve_number"][b] = scs_runoff(p[b], fit_curve_number(p[a], q[a]))
        predicted["curve_number_ia_0.05"][b] = scs_runoff(p[b], fit_curve_number(p[a], q[a], .05), .05)
        split = np.median(wet[a])
        for side in (wet > split, wet <= split):
            cn = fit_curve_number(p[a & side], q[a & side])
            predicted["curve_number_wet_dry"][b & side] = scs_runoff(p[b & side], cn)
    rmse = {k: round(float(np.sqrt(np.mean((v-q)**2))), 2) for k, v in predicted.items()}
    wet_side = wet > np.median(wet)
    own = event_curve_number(p, np.minimum(q, p))
    return {"storms": len(p), "rain_mm_range": [round(p.min(), 1), round(p.max(), 1)],
            "test_rmse_mm": rmse, "curve_number_all_storms": fit_curve_number(p, q),
            "curve_number_dry_start": fit_curve_number(p[~wet_side], q[~wet_side]),
            "curve_number_wet_start": fit_curve_number(p[wet_side], q[wet_side]),
            "single_storm_curve_number_quantiles_10_50_90": np.quantile(own, [.1, .5, .9]).round().tolist(),
            "nldas_over_daymet_rain_quantiles_10_50_90":
                np.quantile(p/events.daymet_rain_mm.clip(lower=1), [.1, .5, .9]).round(2).tolist()}


def plot(events, summary, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), layout="constrained")
    x = np.linspace(0, 90, 200)
    for ax, (gauge, (name, _)) in zip(axes.flat, CATCHMENTS.items()):
        e, s = events[events.gauge == gauge], summary[gauge]
        wet = e.start_flow_mm_per_day > e.start_flow_mm_per_day.median()
        for side, color, label, cn in ((wet, "#0b5fa5", "Wet start", s["curve_number_wet_start"]),
                                       (~wet, "#c8641b", "Dry start", s["curve_number_dry_start"])):
            ax.scatter(e.rain_mm[side], e.runoff_mm[side], s=18, color=color, alpha=.75, label=label)
            ax.plot(x, scs_runoff(x, cn), color=color, lw=1.2, ls="--", label=f"CN {cn:.0f}")
        ax.plot(x, scs_runoff(x, s["curve_number_all_storms"]), color="black", lw=1.8,
                label=f"All storms, CN {s['curve_number_all_storms']:.0f}")
        ax.set(title=f"{name} ({len(e)} storms)", xlabel="Storm rainfall (mm)", ylabel="Direct runoff (mm)",
               xlim=(0, 90), ylim=(-1, 46))
        ax.grid(alpha=.2)
        ax.legend(fontsize=8, loc="upper left")
    fig.suptitle("Observed storms 2000-2002 and fitted SCS curve numbers")
    fig.savefig(path, dpi=120)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    tables, summary = [], {}
    for gauge, (name, area) in CATCHMENTS.items():
        table, found, skipped = storms(a.data, gauge, area)
        tables.append(table)
        summary[gauge] = {"name": name, "area_km2": area, "storms_found": found, "storms_skipped": skipped, **evaluate(table)}
    events = pd.concat(tables)
    events.to_csv(a.output / "events.csv", index=False)
    (a.output / "summary.json").write_text(json.dumps(summary, indent=2))
    plot(events, summary, a.output / "storms.png")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
