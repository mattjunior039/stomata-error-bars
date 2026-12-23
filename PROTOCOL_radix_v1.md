# Replication protocol v1: RADIX root-anatomy traits

Frozen on 22 December 2026, before any predicted value in the table was compared with its annotated value. Until then only the table's shape had been looked at: column names, rows per species and missing values. The RADIX paper itself reports a pooled R² of 0.943 for the aerenchyma ratio and 0.992 to 1.000 for the fluorescence traits.

## Question

Do the species-mean intervals, the gain law and the leverage guard, all fixed on StomataBench, hold for a different trait family and a different model?

## Data

`figures/figure4/GT&PRED.csv` in github.com/y222gu/radix at commit `4190143` (SHA-256 `eebe96c2c39faa79483048acb1ef9af08555d92923d2fb0b0ebfffd5c0f5512f`). It covers the 185 in-distribution test samples. For each trait it gives the value measured from the expert annotation (GT) and the value measured from RADIX's predicted masks (Pred). No model is re-run.

- Traits: aerenchyma ratio, and mean TRITC and FITC intensity in the exodermis and in the endodermis.
- Units: the four species labels (Sorghum 59, Rice 57, Solanum 37, Millet 32). The aerenchyma ratio exists for the three monocots.
- A cell is one unit and one trait, which gives 19 cells.

## Methods, unchanged from StomataBench

- Species means: the regression estimator with jackknife variance against annotated samples alone (`sbuq.py`), at n = 10 and n = 20 where n is at most M/2, 400 draws, 90% level.
- Leverage factor and guard with the threshold 1.10 (`sbuq_guards.py`).
- Per-sample intervals: split conformal on the absolute error, because these traits are not counts. Calibrated on 10 or 20 samples of the same species, 50 draws.
- Loops and seeds are in `replicate_radix.py`.

## Checks

| | Quantity | Passes if |
|---|---|---|
| R1 | Mean coverage of species-mean intervals over cells, at n = 10 and at n = 20 | 0.87 to 0.93 |
| R2 | Median half-width ratio over cells at n = 10 | at most 0.85 |
| R3 | Observed half-width ratio over sqrt((1 - r²) A) t(n - 2)/t(n - 1), at n = 10 | median 0.90 to 1.25, and at least 90% of cells within a factor 1.5 |
| R4 | Leverage guard at n = 10 | coverage 0.87 to 0.93, and no cell turned off whose unguarded ratio was below 0.95 |
| R5 | Mean per-sample coverage, calibrated on 10 and on 20 samples of the same species | 0.88 to 0.93 |

## Reported without a pass rule

- Per-sample coverage when the interval is calibrated on the other species.
- Correlation, bias and width ratio per cell, and medians per trait.
- Sensitivity: the 95% level, and n = 5.

## Not tested here

- Microscope shift. The table covers the in-distribution test set only; the 35 samples from the other microscope have no trait table.
- The per-image guard, which is defined for counts.
- Units mix microscopes and experiments, because the table carries no sample labels.

## Rules

Run once. A failed check is reported as failed. Anything changed afterwards is exploratory.
