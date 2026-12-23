# Confirmation on the locked split

Protocol v1 (SHA-256 `7c122660bb657da9…`), code `sbuq.py` (SHA-256 `c3a7e4bdb406b8e0…`). The locked rows were opened once, after the frozen code had reproduced both pilot tables exactly on development rows.

**Result: all five criteria are met (13 of 13 checks).**

Note added 22 December 2026, after an audit: C2 and C5 hold for any data, so they check the code and not the biology. The evidence is in C1, C3 and C4. See Limits in the README.

| ID | Quantity | Value | Rule | Outcome |
|---|---|---|---|---|
| C1 | median-detector coverage, T-MSWP | 0.460 | < 0.85 | met |
| C1 | median-detector coverage, T-GSH | 0.368 | < 0.85 | met |
| C2 | pooled coverage, n=10 split | 0.910 | 0.88 to 0.93 | met |
| C2 | pooled coverage, n=20 jackknife+ | 0.908 | 0.88 to 0.93 | met |
| C3 | pooled coverage, n=10 | 0.904 | 0.87 to 0.93 | met |
| C3 | coverage in T-GSH, n=10 | 0.899 | >= 0.87 | met |
| C3 | coverage in T-MSWP, n=10 | 0.904 | >= 0.87 | met |
| C3 | pooled coverage, n=20 | 0.903 | 0.87 to 0.93 | met |
| C3 | coverage in T-GSH, n=20 | 0.899 | >= 0.87 | met |
| C3 | coverage in T-MSWP, n=20 | 0.904 | >= 0.87 | met |
| C4 | median half-width ratio, GDINO-SB, T-MSWP | 0.626 | <= 0.85 | met |
| C4 | median half-width ratio, SAM3-OD, T-MSWP | 0.646 | <= 0.85 | met |
| C5 | Spearman, ratio vs sqrt(1-r^2) | 0.978 | >= 0.9 | met |

The rows are in `confirm_criteria.csv`.

Locked data: 27 species-settings for per-image intervals (14,425 images) and 20 with a physical scale for mean density, across 12 T-MSWP taxa and 6 T-GSH taxa, with 15 detectors each.

![Confirmation overview](confirmation_overview.png)

Figure. a, coverage of nominal-90% count intervals on locked species for each of 15 detectors, calibrated on the validation set (before) and recalibrated on 20 target images (after); tick = median. b, half-width of a 90% interval for a species' mean density from 20 hand-counted images plus detector counts, relative to the hand counts alone, against the within-species correlation of detector and hand-counted density; one point per species-setting and detector (270 cells); the curve is sqrt(1 - r^2). c, the same ratio for the 15 other-lab species-settings, by detector; tick = median; bold names were declared primary before unlocking.

## What the locked data show

**Transfer fails (C1).** Intervals calibrated on validation images cover 0.46 of counts for the median detector on another lab's images and 0.37 on the multi-source sets, against a nominal 0.90. The best single detector reaches 0.86 and 0.86.

**Recalibration restores coverage (C2).** Ten target images give 0.910 and twenty give 0.908. Every detector lands between 0.902 and 0.916 at twenty. The intervals stay wide: at twenty images the median width is 0.76 of the mean count for the other lab and 1.83 for the multi-source sets.

**Species-mean intervals are valid (C3).** Coverage is 0.904 at 10 hand counts and 0.903 at 20, against 0.896 and 0.897 for the ordinary t-interval on the same hand counts. 5 of 270 cells fall below 0.87 at 20; the lowest cell at either size is 0.833.

**The declared detectors save hand counting across labs (C4).** With 20 hand counts, GDINO-SB gives a median half-width ratio of 0.63 and SAM3-OD 0.65, so equal precision needs about 39% and 42% of the hand counts. With 50 the ratios are 0.47 and 0.49 (9 species-settings). Four detectors meet the 0.85 line (YOLOv11 0.62, RT-DETRv4 0.81 besides the two declared); the other eleven have medians of 0.90 or more, and the median over all detectors is 0.93.

**The law holds (C5).** The ratio tracks sqrt(1 - r^2) with Spearman correlation 0.978, sitting a median 6% above it.

## Described, not tested

- Wheat (Gibbs): 348 images; median detector 1.07; GDINO-SB 1.07; SAM3-OD 1.07; 0 of 15 detectors below 0.95. No detector helps, as predicted; the cost of trying is an interval about 7% wider.
- Maize (ProScope): 927 images; median detector 1.04; GDINO-SB 0.82; SAM3-OD 0.60; 5 of 15 detectors below 0.95.
- Poplar: 113 images; median detector 0.95; GDINO-SB 0.37; SAM3-OD 0.17; 7 of 15 detectors below 0.95.
- Worst cell: FRCNN-X101 on maize, ratio 1.50. Its count sits at the 100-detection cap on most images, so it is nearly constant; coverage still holds (0.897).
- Best cell: GDINO-SB on *Quercus texana*, ratio 0.14 (r = 0.991).

## Sensitivity

- 95% level: per-image coverage 0.953 at 20 images; species-mean coverage 0.950; ratios 0.64 and 0.65.
- Fixed 0.25 threshold: per-image coverage 0.907; species-mean coverage 0.902; ratios 0.67 and 0.66; validation-calibrated coverage still 0.62 and 0.55.
- Five hand counts: coverage 0.909, but no saving (ratios 1.02 and 0.95; median over all detectors 1.37).

## Deviations and limits

- No deviation in the confirmatory analyses. Five images in species-settings with fewer than 20 images were left out, as the unit definition requires.
- "Other lab" is one lab. All T-MSWP images come from one source, and several of its species-settings are the same species at different magnifications, so the 15 units behind C4 are not 15 independent labs or species.
- The two primary detectors were chosen on development species from the same sources. C4 confirms the choice on new species, not on a new laboratory.
- Hand counting is simulated by hiding existing labels and drawing random subsets.
- Two defects were seen and left untouched under the frozen protocol: the ratio recalibration gives absurdly wide per-image intervals when a detector returns almost no boxes (2 of 405 cells at 10 images), and the mean estimator pays up to 50% in width when a detector's count is nearly constant. Both need a guard, to be developed as exploratory work.
