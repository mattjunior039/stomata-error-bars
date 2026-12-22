# Notes for anyone (or any agent) working in this repository

Read `README.md`, then `PROTOCOL_v1.md`, then `results/REPORT_confirmation.md`.

## Rules

1. `PROTOCOL_v1.md`, `sbuq.py` and `results/split_v1.csv` are frozen. Do not edit them. A change of method is a new protocol version and a new module, reported as exploratory.
2. The locked split has been opened (see `results/UNLOCK_LOG.txt`). It can no longer serve as an untouched test set. New confirmatory claims need new data.
3. Every number in a report must come from a table in `results/`. After any change, run `python reproduce.py PATH/TO/stomatabench_neurips_eval --check results` and keep it ending in `REPRODUCED`.
4. Run `python synthetic_checks.py` before trusting a new or changed estimator.
5. Do not commit StomataBench images or annotations (CC-BY-NC-4.0); this repository holds derived statistics only.

## Open items

- Guards for the two defects listed in the confirmation report (exploratory).
- A second trait family (root aerenchyma from the RADIX release) as a replication.
- Re-run on StomataBench's revised tables (v1.2) once the camera-ready release is out, and report what moved against the tables pinned to commit `dda72be`.
- Label FRCNN-X101 as FRCNN-X101 (CAPPED) in tables and figures at that re-run.
- Choice of licence.
