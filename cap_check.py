"""Descriptive check of the 100-detection cap in StomataBench's per-image table.

usage: python cap_check.py PATH/TO/stomatabench_neurips_eval [--out results]

Writes two small tables:
  cap_check_max_by_model.csv    largest count each detector reports, per threshold column
  cap_check_x101_by_source.csv  FRCNN-X101 by dataset, species and source: images at exactly 100
"""
import argparse
import pathlib

import pandas as pd

THR = ["shared_0p254", "model_specific", "fixed_0p25", "fixed_0p50", "fixed_0p75"]
KEYS = ["dataset", "scientific_name", "source_subset", "calibration_group"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("repo")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    pim = pd.read_csv(pathlib.Path(a.repo) / "results/tables/per_image_measurements.csv.gz", low_memory=False)
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    mx = pim.groupby("model")[THR].max().astype(int)
    mx.columns = ["max_count_" + c for c in THR]
    mx["images"] = pim.groupby("model").size()
    mx["images_at_exactly_100_model_specific"] = (pim.model_specific == 100).groupby(pim.model).sum().astype(int)
    mx["never_above_100"] = mx[["max_count_" + c for c in THR]].max(axis=1) <= 100
    mx.reset_index().to_csv(out / "cap_check_max_by_model.csv", index=False)

    x = pim[pim.model == "FRCNN-X101"].copy()
    for c in ("source_subset", "calibration_group"):
        x[c] = x[c].fillna("none")
    x["at_100_ms"] = x.model_specific == 100
    x["at_100_f025"] = x.fixed_0p25 == 100
    t = x.groupby(KEYS).agg(images=("gt_count", "size"), hand_count_median=("gt_count", "median"),
                            detector_count_median=("model_specific", "median"),
                            at_100_model_specific=("at_100_ms", "sum"), at_100_fixed_0p25=("at_100_f025", "sum")).reset_index()
    t["share_at_100_model_specific"] = (t.at_100_model_specific / t.images).round(4)
    t.to_csv(out / "cap_check_x101_by_source.csv", index=False)

    print("detectors whose count never exceeds 100 in any threshold column:", mx.index[mx.never_above_100].tolist())
    d = x.groupby("dataset").agg(images=("at_100_ms", "size"), at_100=("at_100_ms", "sum"))
    d["share"] = (d.at_100 / d.images).round(3)
    print("FRCNN-X101, images at exactly 100 at its validation-selected threshold, by dataset:")
    print(d.to_string())
    print("wrote", out / "cap_check_max_by_model.csv", "and", out / "cap_check_x101_by_source.csv")


if __name__ == "__main__":
    main()
