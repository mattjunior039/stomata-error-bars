# Notes for anyone (or any agent) working in this repository

Read `README.md`, then `PROTOCOL_v1.md`, then `results/REPORT_confirmation.md`.

## Rules

1. `PROTOCOL_v1.md`, `sbuq.py` and `results/split_v1.csv` are frozen. Do not edit them. A change of method is a new protocol version and a new module, reported as exploratory.
2. The locked split has been opened (see `results/UNLOCK_LOG.txt`). It can no longer serve as an untouched test set. New confirmatory claims need new data.
3. Every number in a report must come from a table in `results/`. After any change, run `python reproduce.py PATH/TO/stomatabench_neurips_eval --check results` and keep it ending in `REPRODUCED`.
4. Run `python synthetic_checks.py` before trusting a new or changed estimator.
5. Do not commit StomataBench images or annotations (CC-BY-NC-4.0); this repository holds derived statistics only.

## Open items

- The guards in `sbuq_guards.py` are exploratory (`results/REPORT_guards.md`). Confirming them needs data that has not been opened.
- The RADIX replication is done (`results/REPORT_radix.md`); its table has been opened and cannot be reused as a test. Two things it exposed need work: intervals that are too narrow when predictions are near-perfect with rare gross errors, and a leverage guard whose threshold does not transfer.
- `sbuq_design.py` holds two exploratory rules for those failures (`results/REPORT_design.md`). Take-all was dropped. The gain floor fixes RADIX coverage at a large cost in width; adopting it is a judgement, and confirming it needs unopened data. Candidates: RADIX's Zeiss samples, and the public crop-cut data of Li et al. 2026 (https://doi.org/10.5281/zenodo.17626117, not opened).
- RADIX's 35 samples from the other microscope have no trait table, and the dataset DOI in the paper did not resolve. Testing the shift case there needs the authors' files.
- Re-run on any later version of StomataBench's tables, and report what moved against the tables pinned to commit `dda72be`.
- Label FRCNN-X101 as FRCNN-X101 (CAPPED) in tables and figures at that re-run.
- Choice of licence.
