# Results: CBD mask QC on PanTSMini labels

Run date: 2026-12-18. Labels: PanTSMini, 9,344 cases (case IDs 1 to 9,901; 557 IDs are not in the table).
Settings: all cases (`LIMIT = 0`), `N_BEST = 200`, `MAX_SLICE_MM = 3.0`, score weights 1.0 / 0.5 / 0.5.
Only label files were read. No CT image was opened.

## Files

| File | Content |
|---|---|
| `summary.csv` | Totals: cases, empty masks, share of broken masks, volume percentiles, median radius and slice thickness |
| `distributions.png` | Histograms of volume, pieces, length, radius, distance to pancreas, slice thickness |
| `review_list.csv` | 60 cases to check by eye: 10 smallest, 10 largest, 10 most pieces, 30 random |
| `best_cases.csv` | The 200 best cases by proxy score, with the measures used |
| `best_vs_all.png` | Volume, length and radius of the best 200 against all cases |

The per-case table (`cbd_per_case.csv`) is not in this repository. Run the notebook to make it.

## Plots

![Histograms of CBD mask volume, pieces, length, radius, distance to pancreas and slice thickness](distributions.png)

*Distribution of the CBD mask measures over all 9,344 cases.*

![Volume, length and radius of the best 200 cases compared with all cases](best_vs_all.png)

*The best 200 cases (proxy score) compared with all cases.*

## Main findings

- 3,761 of 9,344 cases (40%) have no flag.
- 1,253 cases (13.4%) have no CBD mask. 85% of them come from scans with 0.8 mm or 1.5 mm slices. The cause is not known.
- 4,011 of 8,091 non-empty masks (49.6%) have more than one piece.
- 98 pairs of cases (196 cases) have identical mask numbers. They may be copies. The table cannot prove this.
- The best 200 are typical and mostly thin-slice (163 with slices up to 1.0 mm). They are not a sample of the whole dataset.

## Limits

The score uses the shape and position of the masks only. A typical mask can still be wrong. Check the cases by eye (for example in 3D Slicer) before you use them.
The data come from PanTS (CC BY-NC-SA 4.0). This folder has measurements and case IDs only, not labels or images.
