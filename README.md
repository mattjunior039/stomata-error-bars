# stomata-error-bars

Software can count stomata (the pores on a leaf) in microscope images, but its counts drift on new species and new microscopes, and nothing tells you by how much. This project works out how many images still have to be counted by hand to get an error bar you can trust.

It is built on the released files of [StomataBench](https://gummi001.github.io/StomataBench/) (Gummi et al., NeurIPS 2026), which showed that a detector's benchmark score does not guarantee reliable densities. No detector is re-run here. Everything comes from StomataBench's per-image table of hand counts and detector counts for 15 fine-tuned detectors.

What it found, on 18 taxa kept aside until the methods were fixed:

- Error bars tuned where the detector was trained fail elsewhere. For the median detector, intervals meant to hold 90% of the time held for 46% of images from another lab and 37% of images in a multi-source set.
- Ten hand-counted images from the new setting bring that back to 91%.
- For a species average, a detector that tracks hand counts closely cuts the hand counting needed for the same precision to about 40%. Only 4 of the 15 detectors do that on another lab's images, and none helps on wheat.

![Confirmation overview](results/confirmation_overview.png)

The two methods are per-image count intervals (conformal prediction, recalibrated on a few hand-counted images) and species-mean density intervals (a regression estimator with jackknife variance that combines a few hand counts with detector counts on every image).

## Status

Pilot and pre-specified confirmation are complete (21 December 2026). Taxa in the two large external test sets were split by a salted hash into development (one third) and locked (two thirds). Methods and pass criteria were fixed on the development part in `PROTOCOL_v1.md`; the locked part was then analysed once.

| Criterion | Result on locked species | Rule |
|---|---|---|
| C1 Validation-set calibration does not transfer | median-detector coverage of 90% intervals: 0.46 (other lab), 0.37 (multi-source) | below 0.85 |
| C2 Target recalibration restores per-image coverage | 0.910 with 10 target images, 0.908 with 20 | 0.88 to 0.93 |
| C3 Species-mean intervals are valid | 0.904 at 10 hand counts, 0.903 at 20 | 0.87 to 0.93 |
| C4 Declared detectors save hand counting across labs | half-width ratio 0.63 (GDINO-SB), 0.65 (SAM3-OD) at 20 hand counts | at most 0.85 |
| C5 Gain follows sqrt(1 - r^2) | Spearman 0.978 | at least 0.9 |

All five are met. Full accounts: `results/REPORT_pilot.md` and `results/REPORT_confirmation.md`.

## Layout

| Path | Contents |
|---|---|
| `PROTOCOL_v1.md` | Frozen protocol: split, fixed choices, criteria C1 to C5 |
| `FORMULAE.md` | Every estimator and criterion written out as the code computes it |
| `sbuq.py` | Estimators and simulation harness, frozen for protocol v1 |
| `reproduce.py` | Regenerates every table from the StomataBench table and checks it against `results/` |
| `synthetic_checks.py` | Coverage checks of the estimators on synthetic data with known truth |
| `figures.py` | Draws both overview figures from the result tables |
| `cap_check.py` | Descriptive check of the 100-detection cap on FRCNN-X101 |
| `sbuq_guards.py`, `explore_guards.py` | Exploratory guards for the two known defects, and their test (`results/REPORT_guards.md`) |
| `PROTOCOL_radix_v1.md`, `replicate_radix.py` | Pre-specified replication on RADIX root-anatomy traits (`results/REPORT_radix.md`) |
| `sbuq_design.py`, `explore_design.py` | Exploratory rules for the two RADIX failures, and their test (`results/REPORT_design.md`) |
| `results/` | Split, result tables, reports, figures, and the log written when the locked rows were opened |

## Reproduce

```bash
git clone https://github.com/gummi001/stomatabench_neurips_eval   # used at commit dda72be
pip install -r requirements.txt
python synthetic_checks.py
python reproduce.py stomatabench_neurips_eval --check results      # about one minute; ends with REPRODUCED
python figures.py
python cap_check.py stomatabench_neurips_eval                      # writes results/cap_check_*.csv
python explore_guards.py stomatabench_neurips_eval                 # writes results/explore_guards_*.csv
python explore_design.py stomatabench_neurips_eval "radix/figures/figure4/GT&PRED.csv"   # needs github.com/y222gu/radix at commit 4190143
```

`reproduce.py` rebuilds the split (SHA-256 `7c3baf43…`), the pilot tables, the confirmation tables and the sensitivity table, and compares each with the committed copy.

## Limits

- Criteria C2 and C5 cannot fail. A detector unrelated to the truth gives the same per-image coverage and the same match to sqrt(1 - r^2), so both check the code and not the biology. The evidence is in C1, C3 and C4. The same holds for checks R3 and R5 of the RADIX replication.
- The protocols were fixed before the data were opened, but the first push to this repository came after. The order is recorded only in `results/UNLOCK_LOG.txt` and `results/RADIX_RUN_LOG.txt`.
- The locked evidence is 18 to 20 units from 15 species. Each unit is counted once per detector, so the 270 to 300 cells are not independent.
- An interval is for the mean over the images collected for a unit, not for the species as a whole.
- "Other lab" is one laboratory's dataset, and several of its units are the same species at different magnifications.
- The two primary detectors were chosen on development species from the same sources, so the confirmation tests new species, not a new laboratory.
- Hand counting is simulated by hiding existing labels and drawing random subsets; in use, the images to hand count must be chosen at random.
- Two known defects are documented in `results/REPORT_confirmation.md` and left unchanged in the frozen code: very wide per-image intervals when a detector returns almost no boxes, and a width penalty when a detector's count saturates. `results/REPORT_guards.md` tests a guard for each; those results are exploratory.
- FRCNN-X101 is capped and should be read as FRCNN-X101 (CAPPED). In the StomataBench table at commit `dda72be` it is the only detector whose count never exceeds 100 in any threshold column, and its validation-selected threshold is 0.003. At that threshold it reports exactly 100 on 3,464 of 8,229 T-GSH images and 619 of 10,715 T-MSWP images (`results/cap_check_x101_by_source.csv`). Its rows are kept as computed.
- Results are pinned to the StomataBench table at commit `dda72be`. Nothing here has been re-run on a later version of it.
- A pre-specified replication on RADIX root-anatomy traits passed seven of nine checks. The gain law held. Species-mean coverage failed at n = 20 (0.83), because near-perfect predictions with one gross error make the interval too narrow, and the leverage guard turned off predictions that were helping. See `results/REPORT_radix.md`.
- Two rules for those failures were tried on the opened tables (`results/REPORT_design.md`, exploratory). Hand-counting the images with extreme detector values for certain did not help and was dropped. A floor on the reported width restored coverage on RADIX but gives up most of the gain there. The guard's false alarms are not solved.
- The species-mean estimator is not new. It is the classical regression estimator, and the same family as PPI++; Li et al. 2026 use it for zone-average crop yield and give the large-sample gain law (`FORMULAE.md`). What this repository adds is the test on stomatal density, the behaviour at 10 to 50 hand counts, and the failure cases.

## Data and licences

This repository contains no StomataBench images or annotations. Its tables are statistics derived from `results/tables/per_image_measurements.csv.gz` in the StomataBench evaluation repository (code and result tables MIT; images and annotations CC-BY-NC-4.0). Please cite StomataBench when using these results:

> Gummi SR, Zhang HK, Pack C, Solanki S, Chang Y. StomataBench: Measuring Taxonomic Generalization in Stomatal Detection. NeurIPS 2026, Track on Evaluations and Datasets.

No licence has been chosen for this repository yet.

## Maintainer

Matthew Flowerhill
