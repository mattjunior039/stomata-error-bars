# Pilot: error bars for automated stomatal density

Development split only. 18 taxa (14,430 images) are locked and were not analysed.

## What was run

StomataBench's released per-image table gives, for 15 fine-tuned detectors, the hand count and each detector's count on every test image. No detector was re-run. Before any error was computed, taxa in the two large external test sets were split by a salted hash into development (one third) and locked (two thirds); `split_v1.csv` records it. Each detector is used at its own threshold chosen on the validation set. The three estimators were first checked on synthetic data with known truth.

## Results

![Pilot overview](pilot_overview.png)

Figure. a, coverage of nominal-90% count intervals calibrated on the validation set (OD-Valid) and applied elsewhere; one dot per detector (15), tick = median. b, width of recalibrated intervals after 20 hand-counted target images, per species-setting and detector; boxes are quartiles, whiskers the 5th to 95th percentile. c, half-width of a 90% interval for a species' mean density from 20 hand-counted images plus detector counts on all images, relative to the 20 hand counts alone; one point per species-setting and detector (255 cells).

**Intervals calibrated in-distribution do not transfer.** On held-out validation images coverage is 0.90. On new species of a training genus, imaged on the training microscope (L1), the median detector covers 0.71, and 13 of 15 detectors fall below 0.85. It is 0.38 on a new microscope, 0.38 on another lab's images and 0.23 on the multi-source monocot sets.

**Recalibrating on target images restores coverage, at a price.** With 10 hand-counted images of the target species and setting, split-conformal coverage is 0.909; with 20, jackknife+ coverage is 0.905. Ten is close to the floor: a 90% interval needs at least 9 calibration images, and a two-sided signed interval needs 19. The intervals are wide. Median width relative to the mean count is 0.33 on training species, 0.67 on new species with the same microscope, 0.99 for another lab and 3.14 for the multi-source sets.

**For a species mean the detector earns its keep when it correlates with hand counts.** The regression estimator with jackknife variance held 90% coverage at every sample size (0.915, 0.905, 0.903, 0.900 at n = 5, 10, 20, 50). Its gain over hand counting alone follows sqrt(1 - r^2), where r is the within-species correlation between detector and hand-counted density (correlation 0.994 across 255 cells at n = 20). Bias does not matter; correlation does.

| Target | Species-settings | Bias of raw detector mean (median) | Hand counts alone, 20 images | Half-width ratio, median detector | Hand counts needed for equal precision | GDINO-SB ratio | SAM3-OD ratio |
|---|---|---|---|---|---|---|---|
| Training species, new plants | 2 | 6% | ±5% | 0.52 | 27% | 0.47 | 0.50 |
| New species, same microscope | 4 | 24% | ±11% | 0.59 | 35% | 0.51 | 0.51 |
| Other lab and annotators | 9 | 29% | ±9% | 0.88 | 77% | 0.70 | 0.70 |
| Multi-source monocot (barley) | 2 | 70% | ±13% | 1.03 | 106% | 0.63 | 0.48 |

At n = 5 the estimator costs more than it returns (median ratio 1.09); at n = 10 the median is 0.75. Results at the paper's fixed 0.25 threshold differ by at most 0.03 in median ratio.

## Limits

- Few species-settings stand behind some rows: the same-microscope row at n = 20 rests on 4 species, the monocot row on barley alone.
- Hand counting is simulated by hiding existing labels and drawing random subsets. In use, the images to hand count must be chosen at random.
- GDINO-SB and SAM3-OD were singled out after seeing these results, so the locked data must test them as a pre-declared choice.
- Ground truth in the external sets is other annotators' counts. Part of what appears as detector bias there is a difference in counting convention.
- The jackknife+ guarantee is formally 80% at this setting; 90% is what was observed.
