# Protocol v1: confirmation on the locked split

Status: approved by the user on 21 December 2026, with the split and criteria as written, before any locked row was analysed. Decisions 1 to 3 below are settled as proposed; 4 and 5 remain open.

Operational definitions fixed at approval, before the locked rows were read: "pooled coverage" is the mean over cells, one cell being one unit and one detector; C1 pools all images of locked units within a dataset, per detector, and takes the median over the 15 detectors; C4 takes the median over locked T-MSWP units; C5 uses every locked cell at n = 20. Seeds: 12 for per-image intervals, 13 for species means.

## Question

When an off-the-shelf stomatal detector is used on a new species, microscope or lab, how many images must still be counted by hand to get (1) a per-image count interval and (2) a species-mean density interval that hold their stated coverage, and how much hand counting does the detector save?

## Approaches considered

1. Per-image conformal intervals only. Simple and distribution-free, but the pilot shows they are wide under shift and they are not the quantity physiologists compare.
2. Species-mean intervals that combine a few hand counts with detector counts on every image. This is the quantity of interest, and the pilot shows real gains where the detector correlates with hand counts.
3. Fine-tuning detectors on target images. Out of scope: it needs the 38 GB of images and GPUs, and it changes the detector instead of measuring it.

Chosen: 1 and 2 together, from the released per-image table alone. 1 supplies the negative result and the minimum sample sizes; 2 supplies the practical tool.

## Data and split

Source: `results/tables/per_image_measurements.csv.gz` in the StomataBench evaluation repository (commit dda72be), scene-primary images only. Taxa of T-MSWP and T-GSH were ordered by SHA-256 of `stomata-uq-split-v1|dataset|taxon`; the first third is development, the rest locked. `split_v1.csv` has SHA-256 `7c3baf4332e8a75da2e980f654a0284f85ad6743a42de43b9c906a8458d36c1c`. Locked: 12 T-MSWP taxa (8,997 images) and 6 T-GSH taxa (5,433 images), including Gibbs wheat, maize and the large *Populus* and *Quercus* sets.

## Fixed choices

- Unit: one species in one acquisition setting (dataset, species, source subset, calibration group), with at least 20 images.
- Detector output: count at each detector's validation-selected threshold. Sensitivity: fixed 0.25.
- Level: 90%. Sensitivity: 95%.
- Per-image intervals: split conformal with score |y - p| / sqrt(p + 1); jackknife+ around a leave-one-out ratio recalibration. Calibration sizes 10, 20, 50; 50 random draws.
- Species means: regression estimator with delete-one jackknife variance, t quantile with n - 2 degrees of freedom, finite-population correction. Labelled sizes 10, 20, 50, at most half the unit's images; 400 draws.
- Primary detectors: GDINO-SB and SAM3-OD. All 15 are reported.
- Code: the pilot's functions, unchanged, with fixed seeds.

## Confirmatory analyses and pass criteria

| ID | Claim | Passes if, on locked units |
|---|---|---|
| C1 | Validation-set calibration does not transfer | median-detector coverage below 0.85 in T-MSWP and in T-GSH |
| C2 | Target recalibration restores coverage | pooled coverage between 0.88 and 0.93 at n = 10 (split) and n = 20 (jackknife+) |
| C3 | Species-mean intervals are valid | pooled coverage between 0.87 and 0.93 at n = 10 and n = 20, and no dataset below 0.87 |
| C4 | Foundation-model-derived detectors save hand counting across labs | median half-width ratio at most 0.85 at n = 20 for GDINO-SB and for SAM3-OD in T-MSWP |
| C5 | Gain follows the correlation law | Spearman correlation of at least 0.9 between the ratio and sqrt(1 - r^2) at n = 20 |

A failed criterion is reported as failed. C4 failing would mean the tool's practical value is limited to same-microscope work.

## Not confirmatory

Gibbs wheat, maize and poplar in T-GSH are reported descriptively, with the prediction that most detectors give no gain on wheat. Any rule for declining to use a detector is exploratory: the pilot's simple rule (take the narrower interval) lost coverage at small n. The n = 5 results, the 95% level and the fixed-threshold runs are sensitivity analyses.

## Decisions for you

1. Approve the split as it stands, or change it before anything locked is opened.
2. Keep GDINO-SB and SAM3-OD as the primary detectors, or name others.
3. Keep 90% as the primary level.
4. Write to the StomataBench authors before the confirmation run, or after.
5. Say where the repository should live.
