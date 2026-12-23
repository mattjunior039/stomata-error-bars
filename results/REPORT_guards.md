# Guards for the two known defects (exploratory)

These guards were designed on the development species after the held-out species had been opened, so every held-out number here is exploratory. Protocol v1 and its tables are unchanged, and the unguarded columns in the new tables equal the protocol tables exactly.

Code: `sbuq_guards.py`, `explore_guards.py`. Tables: `results/explore_guards_*.csv`.

Both guards decide from detector output alone and never from a hand count, so they leave the coverage arguments of the intervals intact.

## 1. Per-image intervals when a detector returns almost no boxes

The jackknife+ ratio interval divides by a sum of detector counts. When most images get no boxes, that sum can be zero and the interval becomes absurdly wide.

Rule: take the n calibration counts and the new image's count, set the two largest aside, and use the jackknife+ ratio interval only if the rest sum to at least n. Otherwise use split conformal.

| Species | n | Cells | Absurd widths, jackknife+ | Absurd widths, guarded | Coverage, jackknife+ | Coverage, guarded |
|---|---|---|---|---|---|---|
| Development | 10 | 405 | 8 | 0 | 0.909 | 0.909 |
| Development | 20 | 360 | 2 | 0 | 0.905 | 0.905 |
| Development | 50 | 180 | 1 | 0 | 0.903 | 0.903 |
| Held-out | 10 | 405 | 2 | 0 | 0.909 | 0.910 |
| Held-out | 20 | 390 | 0 | 0 | 0.908 | 0.908 |
| Held-out | 50 | 360 | 0 | 0 | 0.903 | 0.904 |

An absurd width is one above 20 times the unit's mean hand count. The guard changed 49 of 1,155 held-out cells. The widest guarded interval on held-out species is 8.3 times the mean count, against 2 billion times without the guard.

## 2. Species means when detector counts pile up on one value

The regression estimator fits a slope. If most images share one detector value, as with a capped detector, some samples contain almost no spread and the slope is unstable. FRCNN-X101 on maize was 50% wider than hand counting alone for this reason.

The leverage factor measures this from the detector's densities on all M images, before any hand counting:

    A_n = mean over samples of  1 + n (Fbar - fbar_S)^2 / (fpc S_ff)
    E   = A_n / (1 + 1/(n - 3))

For a normally distributed detector E is 1. Rule: if E is above 1.10, report hand counts alone at that n.

| Species | n | Cells | Turned off | Of those, detector was helping | Worst width ratio before | After |
|---|---|---|---|---|---|---|
| Development | 10 | 375 | 13 | 0 | 2.58 | 1.28 |
| Development | 20 | 255 | 2 | 0 | 1.30 | 1.20 |
| Development | 50 | 135 | 0 | 0 | 1.05 | 1.05 |
| Held-out | 10 | 300 | 17 | 1 | 1.94 | 1.27 |
| Held-out | 20 | 270 | 3 | 0 | 1.50 | 1.15 |
| Held-out | 50 | 180 | 0 | 0 | 1.06 | 1.06 |

Coverage holds (held-out: 0.903, 0.903 and 0.899 at n = 10, 20 and 50, against 0.904, 0.903 and 0.899 unguarded). The check 4 values are unchanged (0.626 for GDINO-SB, 0.646 for SAM3-OD). FRCNN-X101 on maize is turned off at n = 10 and n = 20.

## 3. A sharper gain law

Protocol v1 found that the width ratio follows sqrt(1 - r^2). Adding the leverage factor explains most of what was left:

    width ratio  ~  sqrt((1 - r^2) A_n) t(0.95; n - 2) / t(0.95; n - 1)

| Held-out species | n = 10 | n = 20 | n = 50 |
|---|---|---|---|
| Worst error of sqrt(1 - r^2) | 1.94x | 1.51x | 1.07x |
| Worst error with A_n | 1.19x | 1.20x | 1.06x |
| Median observed / predicted, sqrt(1 - r^2) | 1.17 | 1.06 | 1.02 |
| Median observed / predicted, with A_n | 1.07 | 1.03 | 1.01 |

The median A_n is 1.15, 1.06 and 1.02 at n = 10, 20 and 50, which matches 1 + 1/(n - 3). So most of the 6% gap reported at n = 20 is the cost of fitting a slope.

## Limits

- Exploratory. The threshold 1.10 was set on the development species, where it turned off no cell that was helping.
- On held-out species the mean guard turned off one cell that was helping: SAM3-OD on *Quercus nigra* at n = 10, where the detector had cut the width to 0.26.
- The guard removes the blow-ups, not the ordinary cost of a detector that does not track the hand counts. That cost is still up to 27% at n = 10 and 15% at n = 20.
- A_n needs the detector run on every image of the unit first, which the method already requires.
- All numbers are tied to the StomataBench table at commit `dda72be`.
