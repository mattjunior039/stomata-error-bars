# Replication on RADIX root-anatomy traits

Protocol: `PROTOCOL_radix_v1.md`, frozen before any predicted value was compared with its annotated value. Run once on 22 December 2026 (`results/RADIX_RUN_LOG.txt`). Code: `replicate_radix.py`. Tables: `results/radix_*.csv`.

Data: the 185 in-distribution test samples of RADIX, four species, five traits, 19 cells. For each trait the table gives the value from the expert annotation and the value from RADIX's predicted masks.

## Outcome

Seven of the nine check values pass. Coverage at n = 20 and the leverage guard fail.

Note added 22 December 2026, after an audit: R3 and R5 hold for any data, so they check the code. Of the five values that could fail on data (R1 twice, R2, R4 twice), three pass. See Limits in the README.

| Check | Value | Passes if | Result |
|---|---|---|---|
| R1. Coverage of species-mean intervals, n = 10 | 0.881 | 0.87 to 0.93 | pass |
| R1. Coverage of species-mean intervals, n = 20 | 0.832 | 0.87 to 0.93 | fail |
| R2. Median half-width ratio, n = 10 | 0.050 | at most 0.85 | pass |
| R3. Median observed / predicted ratio, n = 10 | 1.03 | 0.90 to 1.25 | pass |
| R3. Cells within a factor 1.5 of the prediction | 19 of 19 | at least 90% | pass |
| R4. Coverage with the leverage guard, n = 10 | 0.883 | 0.87 to 0.93 | pass |
| R4. Cells turned off although the prediction was helping | 4 | 0 | fail |
| R5. Per-sample coverage, 10 samples of the same species | 0.907 | 0.88 to 0.93 | pass |
| R5. Per-sample coverage, 20 samples of the same species | 0.900 | 0.88 to 0.93 | pass |

## What held

- The gain law. Within-species correlation ran from 0.84 to above 0.999, and the half-width ratio stayed within a factor 1.5 of sqrt((1 - r²) A) in every cell, with a median of 1.03.
- The size of the gain. The median half-width ratio at n = 10 is 0.34 for the aerenchyma ratio and 0.03 to 0.05 for the four fluorescence traits.
- Per-sample intervals recalibrated on the same species.

## What failed

### Coverage at n = 20

Two cells cause it: exodermis TRITC and exodermis FITC in sorghum, with coverage 0.61 and 0.60 at n = 20, and 0.72 and 0.74 at n = 10.

What follows was worked out after the run and is exploratory (`results/radix_posthoc_error_size.csv`).

- In each of the two cells one sample out of 59 holds about 80% of the squared prediction error.
- The annotated subsample usually misses that sample. The interval's half-width is then 2% to 3% of the mean, and it takes no account of that sample. Coverage is 0.42 to 0.45 at n = 20 when the sample is not annotated, and 1.00 when it is.
- The estimate itself is still far closer to the truth than annotated samples alone: an RMSE of 1.2% to 2.2% of the mean, against 16% to 34%.
- Leaving those two cells out, coverage is 0.898 at n = 10 and 0.890 at n = 20.

So when predictions are almost perfect apart from rare gross errors, the interval is too narrow at small n. StomataBench did not show this, because its detectors were never that close to the hand counts.

### The leverage guard

At n = 10 it turned off 5 of 19 cells. In four of them the prediction was cutting the width to between 0.02 and 0.05 of annotated samples alone. The threshold of 1.10 set on StomataBench does not carry over to these traits.

## Reported without a pass rule

- Calibrated on the other species, per-sample coverage ran from 0.49 to 1.00 across cells against a nominal 0.90. Intervals do not transfer between species.
- At the 95% level, species-mean coverage is 0.921 at n = 10 and 0.900 at n = 20. At n = 5 and the 90% level it is 0.882.
- Annotated samples alone also fall a little short of 0.90: 0.881 at n = 10 and 0.884 at n = 20.
- After the run: in all 29 cells the regression estimate has the smaller RMSE. The median is 0.6% of the mean against 12% at n = 10.

## Limits

- Four species, one model, no microscope shift.
- Units mix microscopes and experiments, because the table carries no sample labels.
- Annotated and predicted values come from masks on the same image, which is why the correlations are so high.
- The RADIX repository has no licence file, and the dataset DOI given in the paper did not resolve on 22 December 2026.
