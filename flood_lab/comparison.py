"""Select a DEM using an explicit selection split; report independent holdout errors."""
from pathlib import Path
import csv
import json
import numpy as np
from .terrain import dem_metrics


def compare(csv_path, output):
    with open(csv_path, newline="") as file:
        reader = csv.DictReader(file)
        fields = reader.fieldnames or []
        if not {"survey_m", "split"}.issubset(fields):
            raise ValueError("CSV needs survey_m, split and one or more candidate *_m columns")
        candidates = [name for name in fields if name.endswith("_m") and name != "survey_m"]
        rows = list(reader)
    if not candidates or not rows or any(r["split"] not in ("selection", "holdout") for r in rows):
        raise ValueError("Use candidate *_m columns and split values selection/holdout")
    subsets = {name: [r for r in rows if r["split"] == name] for name in ("selection", "holdout")}
    if any(len(values) < 3 for values in subsets.values()):
        raise ValueError("Need at least three paired samples in EACH split")
    results = {}
    for candidate in candidates:
        results[candidate] = {}
        for split, values in subsets.items():
            predicted = np.array([float(r[candidate]) for r in values])
            surveyed = np.array([float(r["survey_m"]) for r in values])
            results[candidate][split] = dem_metrics(predicted, surveyed)
    chosen = min(results, key=lambda name: results[name]["selection"]["rmse_m"])
    report = {"source_csv": str(csv_path), "chosen_on_selection_split": chosen, "candidates": results,
              "limitations": ["Input samples must be independently obtained and use matched vertical datums",
                              "Split independence and spatial representativeness are the user's responsibility",
                              "Holdout metrics are reported, not used for selection; no survey/DEM merging performed"]}
    out = Path(output)
    if out.exists():
        raise FileExistsError("Choose a fresh JSON output path")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False))
    return report
