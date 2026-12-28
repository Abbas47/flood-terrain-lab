# Runoff check: SCS curve numbers against 301 observed storms

The terrain case study says nothing about runoff. This page tests the SCS-CN method itself on catchments with measured rainfall and streamflow.

![Observed storms and fitted curves](storms.png)

## Data

Four rural, mostly forested US catchments, hourly, 2000 to 2002, from the CAMELS sample kept in the [NeuralHydrology](https://github.com/neuralhydrology/neuralhydrology) test data (commit `ab4df04`). Streamflow is from the USGS. Rainfall is NLDAS, a gridded estimate and not a local gauge. Daymet was used to exclude snow and to cross-check rainfall.

The CAMELS authors ask users to cite [Newman and others, 2015](https://doi.org/10.5194/hess-19-209-2015) and [Addor and others, 2017](https://doi.org/10.5194/hess-2017-169).

## Method

1. A storm has at least 10 mm of rain and is separated by 24 dry hours.
2. Storms with snow on the ground, air below 2 °C or gaps in flow were removed. 301 of 389 remain.
3. Direct runoff is the flow above a straight line from the start of rain to `0.83 A^0.2` days after it ends (A in km²), or to the next storm if that is sooner.
4. Curve numbers were fitted on alternate storms and tested on the others, then swapped, so every storm is predicted once from data that excludes it.

Steps 1 to 3, the single curve number, the `Ia = 0.05 S` variant and the constant percentage were fixed before looking at results. The wet and dry split was added afterwards, once the scatter was visible.

## Results

Error on storms not used for fitting (RMSE, mm of runoff). Lower is better; the best value is in bold.

| Catchment | Storms | Constant percentage | One CN | One CN, Ia = 0.05 S | Wet and dry CN |
| --- | --- | --- | --- | --- | --- |
| Falling River, VA | 78 | **2.41** | 3.94 | 3.23 | 3.59 |
| Marsh Creek, PA | 79 | 4.72 | 4.03 | 4.09 | **3.08** |
| Narraguagus River, ME | 66 | 3.62 | 3.10 | 3.01 | **2.78** |
| Brokenstraw Creek, PA | 78 | 6.51 | 8.33 | 7.84 | **5.77** |

"Constant percentage" predicts the same share of rainfall as runoff for every storm.

| Catchment | CN, all storms | CN, dry start | CN, wet start | CN from single storms (10th to 90th percentile) |
| --- | --- | --- | --- | --- |
| Falling River, VA | 65 | 60 | 72 | 66 to 87 |
| Marsh Creek, PA | 76 | 62 | 82 | 67 to 90 |
| Narraguagus River, ME | 76 | 57 | 78 | 70 to 89 |
| Brokenstraw Creek, PA | 76 | 65 | 90 | 71 to 94 |

"Wet" and "dry" mean streamflow at the start of the storm above or below the median for that catchment.

- One fixed curve number is worse than a constant percentage in two of four catchments.
- Splitting by starting wetness lowers the error of the curve number method in all four.
- The same rainfall can give very different runoff. In Marsh Creek, 50 mm in June 2001 produced 1.2 mm of runoff, and 59 mm in May 2002 produced 36 mm.

This agrees with [published work on ten forested US watersheds](https://research.fs.usda.gov/treesearch/43103), where tabulated curve numbers were inaccurate for nine.

## Limits

- Rainfall is uncertain. For the middle 80% of storms, NLDAS totals were 0.68 to 1.71 times Daymet across the four catchments. In one Brokenstraw Creek storm (February 2001), 11 mm of rain gave 22 mm of runoff, which points to missed rain or snowmelt.
- The largest storm is 83 mm. Nothing here tests design storms, which are often much larger.
- Curve numbers were made for small catchments and daily rainfall. These catchments cover 114 to 785 km², and some storms last several days.
- Other baseflow methods would give different runoff values.
- These are not the Logan River. Its flow is driven by snowmelt, which SCS-CN does not describe.

## Reproduce

See the commands at the top of [`scripts/camels_runoff_check.py`](../../scripts/camels_runoff_check.py). The storms are in [events.csv](events.csv) and all figures in [summary.json](summary.json).
