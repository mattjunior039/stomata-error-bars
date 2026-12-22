# stomata-error-bars

Statistically valid error bars for automated stomatal counts and densities, built on the released files of [StomataBench](https://gummi001.github.io/StomataBench/) (Gummi et al., NeurIPS 2026).

StomataBench shows that a stomatal detector's benchmark score does not guarantee reliable density estimates on a new species, microscope or lab, and concludes that target-domain calibration remains necessary. This project supplies the calibration step and measures what it buys:

1. **Per-image count intervals** (conformal prediction), recalibrated on a few hand-counted images from the target species and setting.
2. **Species-mean density intervals** that combine a few hand counts with detector counts on every image (a regression estimator with jackknife variance).

No detector is re-run. Everything is computed from StomataBench's per-image table of hand counts and detector counts for 15 fine-tuned detectors.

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

![Confirmation overview](results/confirmation_overview.png)

In short: intervals calibrated where the detector was trained fail everywhere else; ten or more hand-counted target images restore coverage; for a species mean, a detector that correlates well with hand counts cuts the hand counting needed for a given precision to about 40%, and only 4 of the 15 detectors do so across labs. On wheat no detector helps.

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
| `results/` | Split, result tables, reports, figures, and the log written when the locked rows were opened |

## Reproduce

```bash
git clone https://github.com/gummi001/stomatabench_neurips_eval   # used at commit dda72be
pip install -r requirements.txt
python synthetic_checks.py
python reproduce.py stomatabench_neurips_eval --check results      # about one minute; ends with REPRODUCED
python figures.py
python cap_check.py stomatabench_neurips_eval                      # writes results/cap_check_*.csv
```

`reproduce.py` rebuilds the split (SHA-256 `7c3baf43…`), the pilot tables, the confirmation tables and the sensitivity table, and compares each with the committed copy.

## Limits

- "Other lab" is one laboratory's dataset, and several of its units are the same species at different magnifications.
- The two primary detectors were chosen on development species from the same sources, so the confirmation tests new species, not a new laboratory.
- Hand counting is simulated by hiding existing labels and drawing random subsets; in use, the images to hand count must be chosen at random.
- Two known defects are documented in `results/REPORT_confirmation.md` and left unchanged in the frozen code: very wide per-image intervals when a detector returns almost no boxes, and a width penalty when a detector's count saturates.
- FRCNN-X101 is capped and should be read as FRCNN-X101 (CAPPED). In the StomataBench table at commit `dda72be` it is the only detector whose count never exceeds 100 in any threshold column, and its validation-selected threshold is 0.003. At that threshold it reports exactly 100 on 3,464 of 8,229 T-GSH images and 619 of 10,715 T-MSWP images (`results/cap_check_x101_by_source.csv`). Its rows are kept as computed.
- Results are pinned to the StomataBench table at commit `dda72be`. The StomataBench authors have said revised tables (v1.2) are coming with their camera-ready release; nothing here has been re-run on them yet.

## Data and licences

This repository contains no StomataBench images or annotations. Its tables are statistics derived from `results/tables/per_image_measurements.csv.gz` in the StomataBench evaluation repository (code and result tables MIT; images and annotations CC-BY-NC-4.0). Please cite StomataBench when using these results:

> Gummi SR, Zhang HK, Pack C, Solanki S, Chang Y. StomataBench: Measuring Taxonomic Generalization in Stomatal Detection. NeurIPS 2026, Track on Evaluations and Datasets.

No licence has been chosen for this repository yet.

## Maintainer

Matthew Flowerhill
