# CBD mask QC

Checks the completeness, shape and position of common bile duct (CBD) masks in label files such as PanTS.
It reads **label files only** (no CT images). It cannot prove that a mask is correct. It finds masks that need a manual check.

## Files

| File | Use |
|---|---|
| `cbd_qc.ipynb` | Notebook: per-case measures, summary, plots, review list, and the best-200 selection |
| `cbd_qc.py` | Command-line version of the per-case measures, summary, plots and review list (no best-200 selection) |
| `requirements.txt` | Python packages |

## Install

```
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

## Run

Notebook: open `cbd_qc.ipynb`, set `ROOT` (label folder) in the settings cell, keep `LIMIT = 50` for a first test, then run all cells. Set `LIMIT = 0` for all cases.

Script:

```
python cbd_qc.py --root /path/to/PanTS_labels --out qc_out --limit 50
```

Two label layouts are handled:

- one file per structure: `<case>/segmentations/common_bile_duct.nii.gz`
- one combined label map per case, where value 7 is the CBD (PanTS class map)

Label IDs differ between datasets. For other datasets, set the class IDs at the top of the code by name.

## Measures

Volume, number of connected pieces, length in z, mean radius (from the centerline), distance to the pancreas, liver and gall bladder, and slice thickness.

## Flags

| Flag | Rule |
|---|---|
| `EMPTY` | no CBD voxel |
| `FRAGMENTED` | more than 1 connected piece |
| `TINY` / `HUGE` | volume under the 1st or over the 99th percentile |
| `VERY_THIN` | mean radius under 1 mm |
| `FAR_FROM_PANCREAS` | more than 20 mm from the pancreas mask |
| `FAR_FROM_LIVER` | more than 40 mm from the liver mask |

A flag is a warning, not proof of an error.

## Outputs (in `qc_out/`)

`cbd_per_case.csv`, `summary.csv`, `review_list.csv`, `distributions.png`. The notebook also writes `best_cases.csv` and `best_vs_all.png`.

## Best-N selection (notebook)

1. Filter: non-empty, one piece, no flag, slice thickness up to `MAX_SLICE_MM`.
2. Score: typical volume, length and radius (weight 1.0), distance to the pancreas (0.5), thin slices (0.5).
3. Keep the top `N_BEST` cases.

The score uses geometry only. It prefers typical, thin-slice cases and may drop real but unusual ducts. Check the selected cases by eye (for example in 3D Slicer).

## Results

Results of one run on PanTSMini labels (9,344 cases) are in [`results/`](results/README.md).

![Histograms of CBD mask volume, pieces, length, radius, distance to pancreas and slice thickness](results/distributions.png)

## Data

Do not commit label or image data. Check the license of the dataset you use (PanTS: CC BY-NC-SA 4.0).
