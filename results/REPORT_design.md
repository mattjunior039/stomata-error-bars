# Two fixes for the RADIX failures, tested on opened data

Exploratory. Every table used here had been opened before, so nothing below is a confirmed result. `PROTOCOL_v1.md`, `sbuq.py` and the split are unchanged.

## The two problems

The RADIX replication (`REPORT_radix.md`) left two problems with species-mean intervals.

1. When predictions are near-perfect except for one badly wrong sample, the interval is far too narrow whenever that sample is not among the annotated ones.
2. The leverage guard switched off predictions that were helping.

## Two rules

Both are decided from predicted values and the number of annotated samples n, before any annotation (`sbuq_design.py`).

Take-all. Annotate for certain the samples whose predicted value lies more than 3.5 robust standard deviations from the median, most extreme first, using at most a quarter of the n annotations. Draw the rest at random from the other samples and use the regression estimator there.

Gain floor. Never report a half-width below `sqrt(1 - alpha^(1/n))` times the half-width from annotation alone. At 90% that is 0.45 at n = 10, 0.33 at n = 20 and 0.21 at n = 50.

The reasoning behind the floor: if a share p of samples carries a gross error, n random annotations all miss it with probability (1 - p)^n. That stays above alpha until p reaches 1 - alpha^(1/n). If the model is useless on that share and exact elsewhere, the true ratio is about sqrt(p), so n clean annotations cannot support a smaller one. As a sample size, n annotations can stand in for at most about 49, 184 and 1,111 at n = 10, 20 and 50.

The floor assumes an unseen error as large as the spread between samples. That is a choice, not a theorem.

## Results

400 random draws per cell, seeds 301, 313 and 401. Ratios are half-widths against n random annotations alone. "Low" counts cells with coverage below 0.85.

| Data | n | Procedure | Cells | Coverage | Low | Median ratio | Worst ratio |
|---|---|---|---|---|---|---|---|
| RADIX | 10 | regression | 19 | 0.871 | 5 | 0.049 | 0.921 |
| RADIX | 10 | regression + floor | 19 | 0.994 | 0 | 0.454 | 0.946 |
| RADIX | 10 | take-all | 19 | 0.869 | 4 | 0.050 | 1.017 |
| RADIX | 20 | regression | 10 | 0.834 | 2 | 0.069 | 0.317 |
| RADIX | 20 | regression + floor | 10 | 0.993 | 0 | 0.330 | 0.355 |
| RADIX | 20 | take-all | 10 | 0.815 | 3 | 0.071 | 0.319 |
| StomataBench held-out | 10 | regression | 300 | 0.902 | 2 | 1.032 | 1.931 |
| StomataBench held-out | 10 | regression + floor | 300 | 0.919 | 0 | 1.032 | 1.933 |
| StomataBench held-out | 10 | guarded | 300 | 0.901 | 4 | 1.000 | 1.343 |
| StomataBench held-out | 10 | take-all | 300 | 0.904 | 2 | 1.075 | 2.045 |
| StomataBench held-out | 20 | regression | 270 | 0.904 | 1 | 0.962 | 1.470 |
| StomataBench held-out | 20 | regression + floor | 270 | 0.913 | 1 | 0.962 | 1.470 |
| StomataBench held-out | 20 | guarded | 270 | 0.904 | 2 | 0.962 | 1.147 |
| StomataBench held-out | 20 | take-all | 270 | 0.905 | 0 | 0.992 | 2.049 |

The development units, n = 50 and three more procedures are in `explore_design_summary.csv`.

### Take-all does not help

On RADIX it leaves coverage where it was: 0.815 at n = 20 against 0.834. In the two sorghum exodermis cells the badly wrong sample is not among the most extreme predictions. It ranks 6th of 59 for TRITC and 3rd of 59 for FITC, and the rule takes it in neither (`explore_design_radix_top_error.csv`).

On StomataBench it makes things worse. On held-out units at n = 20 the median ratio rises from 0.962 to 0.992 and the worst from 1.47 to 2.05. The detector widens the interval in 131 of 270 cells, up from 115. Hand counts spent on extreme images leave fewer for the rest, and nothing comes back for them.

The rule does what it was built for on made-up data with wild detector values (see below). The real tables do not have that pattern. The rule is dropped.

### The floor fixes coverage and costs most of the claimed gain

On RADIX no cell is left below 0.85 (lowest 0.908). The two sorghum exodermis cells go from between 0.60 and 0.69 to 1.00. The price is width. The median ratio goes from 0.049 to 0.454 at n = 10 and from 0.069 to 0.330 at n = 20, and coverage of 0.99 shows the intervals are now wider than they need to be. The floor sets the width in 18 of 19 cells at n = 10 and in all 10 at n = 20.

On StomataBench the floor rarely matters. Over all 1,515 cells, mean coverage moves from 0.903 to 0.912 and the median ratio from 0.880 to 0.881. The floor sets the width in 51 of 300 held-out cells at n = 10, 26 of 270 at n = 20 and 15 of 180 at n = 50. Those are the best detector and species pairs, and there it does cost width: the median ratio goes from 0.323 to 0.484 at n = 10 and from 0.213 to 0.333 at n = 20, while coverage rises from 0.91 to 0.98.

### The leverage guard still gives false alarms

With these draws the guard switched off 4 of 19 RADIX cells at n = 10. Three of them had ratios of 0.02 to 0.05. A rule that looks only at predicted values cannot tell a wide but accurate spread of predictions from a wild one. This is not solved.

## Synthetic checks

`explore_design.py` first runs six made-up populations (M = 300, n = 20, 4,000 draws) and stops if one misbehaves. Coverage, from `explore_design_synthetic.csv`:

| Case | Regression | Take-all | Take-all, guard and floor |
|---|---|---|---|
| Well-behaved detector | 0.903 | 0.905 | 0.905 |
| 5 wild detector values | 0.512 | 0.902 | 0.902 |
| 9 wild detector values, more than the rule may take | 0.474 | 0.636 | 0.902 |
| Exact detector, one wild value | 0.067 | 0.915 | 1.000 |
| Exact detector, one gross error at a typical value | 0.235 | 0.218 | 1.000 |
| Capped detector | 0.911 | 0.915 | 0.899 |

The first version of this check failed in two cases. One put the gross error on the largest detector value, which the rule does not count as extreme, so nothing was taken. The other had nine wild values, and the rule may take five at n = 20. Both cases were rewritten to state what the rule can and cannot do.

## What this means

- A rare gross error cannot be seen until that sample is annotated. Choosing which samples to annotate by their predicted value did not find it.
- The floor is the only protection tested that works, and it is blunt. With it, n annotations report at best a 2.2-fold narrowing at n = 10, 3.0-fold at n = 20 and 4.7-fold at n = 50.
- The confirmed StomataBench results (C1 to C5) are not touched. With the floor, the best detector and species pairs would be reported with wider intervals at n = 10 and n = 20.
- Whether to adopt the floor is a judgement. It gives up the largest gains to guard against a failure seen in one of the two datasets.
- Confirming any of this needs data that has not been opened.
