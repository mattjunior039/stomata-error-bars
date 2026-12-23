#!/usr/bin/env python3
"""Exploratory test of the design rules in sbuq_design.py. Not confirmatory: every table used here was already open.

usage: python explore_design.py PATH/TO/stomatabench_neurips_eval "PATH/TO/radix/figures/figure4/GT&PRED.csv" [--out results]

Species means at 90%, seven procedures, each with n hand counts in total:
  regression            protocol v1: n random hand counts, regression estimator
  regression + floor    the same, never narrower than the gain floor
  guarded               the leverage guard of sbuq_guards.py
  guarded + floor       the leverage guard, then the gain floor
  take-all, hand counts extreme detector values counted for certain, hand counts alone on the other images
  take-all              the same, regression estimator on the other images
  take-all, full        take-all, then the leverage guard and the gain floor on the other images
Half-width ratios are against n random hand counts alone. Writes explore_design_means.csv,
explore_design_summary.csv, explore_design_radix_top_error.csv and explore_design_synthetic.csv.
"""
import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import replicate_radix  # noqa: E402
from reproduce import ALPHA, PRED, make_split  # noqa: E402
from sbuq import batch_mean_cis, prepare  # noqa: E402
from sbuq_design import batch_design_cis, gain_floor, robust_z, take_all  # noqa: E402
from sbuq_guards import E_MAX, excess_leverage, leverage_factor  # noqa: E402

NS = (10, 20, 50)
B = 400
SEEDS = dict(development=301, locked=313, radix=401)
LABELS = {"reg": "regression", "reg_floor": "regression + floor", "guard": "guarded", "guard_floor": "guarded + floor", "ta_hand": "take-all, hand counts",
          "ta_reg": "take-all", "ta_full": "take-all, full"}


def one_cell(y, f, n, rng, draws=B, alpha=ALPHA):
    """Coverage and half-width ratio of each procedure for one unit and one n."""
    y = np.asarray(y, float)
    f = np.asarray(f, float)
    M, truth = len(y), y.mean()
    idx = np.argsort(rng.random((draws, M)), axis=1)[:, :n]
    (c, hc), _, (rg, hr), _ = batch_mean_cis(y, f, idx, alpha)
    e = excess_leverage(leverage_factor(f, idx), n)
    fl = gain_floor(n, alpha) * hc
    d = batch_design_cis(y, f, n, draws, rng, alpha)
    out = {"reg": (rg, hr), "reg_floor": (rg, np.maximum(hr, fl)), "guard": (rg, hr) if e <= E_MAX else (c, hc),
           "guard_floor": (rg, np.maximum(hr, fl)) if e <= E_MAX else (c, hc),
           "ta_hand": d["rest_classical"], "ta_reg": d["rest_regression"], "ta_full": d["full"] if d["use_detector"] else (c, hc)}
    r = np.corrcoef(y, f)[0, 1] if f.std() > 0 and y.std() > 0 else 0.0
    row = dict(M=M, n=n, pearson_r=r, cov_classical=np.mean(np.abs(c - truth) <= hc), excess_leverage=e, k=d["k"],
               excess_leverage_rest=d["excess_leverage"], use_detector_rest=d["use_detector"], floor_binds=float(np.mean(hr < fl)))
    for key, (est, hw) in out.items():
        row[f"cov_{key}"] = np.mean(np.abs(est - truth) <= hw)
        row[f"ratio_{key}"] = hw.mean() / hc.mean()
    return row


def stomatabench_cells(df, models, min_M=20):
    dd = df[df.has_density].copy()
    dd["pred_density"] = dd[PRED] / dd.image_area_mm2
    sz = dd[dd.model == models[0]].groupby(["dataset", "stratum"]).size().rename("M").reset_index()
    for _, st in sz[sz.M >= min_M].reset_index(drop=True).iterrows():
        for mdl in models:
            g = dd[(dd.model == mdl) & (dd.stratum == st.stratum)]
            yield f"{st.dataset} | {st.stratum}", mdl, g.gt_density_per_mm2.to_numpy(float), g.pred_density.to_numpy(float)


def run(cells, ns, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for unit, model, y, f in cells:
        for n in ns:
            if n <= 0.5 * len(y):
                rows.append(dict(unit=unit, model=model, **one_cell(y, f, n, rng)))
    return pd.DataFrame(rows)


def summarise(mm):
    rows = []
    for (data, n), g in mm.groupby(["data", "n"], sort=False):
        for key, label in LABELS.items():
            cov, ratio = g[f"cov_{key}"], g[f"ratio_{key}"]
            rows.append(dict(data=data, n=n, procedure=label, cells=len(g), coverage=cov.mean(), cells_coverage_below_0p85=int((cov < 0.85).sum()),
                             median_ratio=ratio.median(), p90_ratio=ratio.quantile(0.9), worst_ratio=ratio.max(), cells_ratio_above_1=int((ratio > 1).sum()),
                             cells_with_take_all=int((g.k > 0).sum()), cells_detector_off=int((~g.use_detector_rest).sum()) if key == "ta_full" else np.nan))
    return pd.DataFrame(rows)


def radix_top_error(long):
    """Per RADIX cell: the sample with the largest squared residual, and whether its predicted value stands out."""
    rows = []
    for trait, unit, y, f in replicate_radix.cells(long):
        b = np.cov(y, f, ddof=1)[0, 1] / f.var(ddof=1)
        e = (y - y.mean()) - b * (f - f.mean())
        top = int(np.argmax(e ** 2))
        z = robust_z(f)
        rows.append(dict(trait=trait, unit=unit, M=len(y), pearson_r=np.corrcoef(y, f)[0, 1], top_share_of_squared_error=e[top] ** 2 / (e ** 2).sum(),
                         top_error_in_sd_of_y=abs(e[top]) / y.std(ddof=1), top_robust_z=z[top], top_rank_by_robust_z=int((z > z[top]).sum()) + 1,
                         samples_above_z_max=int((z > 3.5).sum()), taken_at_n10=bool(top in take_all(f, 10)), taken_at_n20=bool(top in take_all(f, 20))))
    return pd.DataFrame(rows)


def synthetic_check(out=None):
    """Six made-up populations where the right behaviour is known in advance. Writes them to out if given."""
    rng = np.random.default_rng(20261223)
    M, n, draws = 300, 20, 4000
    y = rng.gamma(16, 8, M)
    exact = y + rng.normal(0, 0.5, M)
    noisy = 0.7 * y + rng.normal(0, 20, M)
    cases = {}
    cases["well-behaved detector"] = (y, noisy)
    f = noisy.copy(); f[rng.choice(M, 5, replace=False)] *= 12
    cases["5 wild detector values (all can be hand-counted)"] = (y, f)
    f = noisy.copy(); f[rng.choice(M, 9, replace=False)] *= 12
    cases["9 wild detector values (more than can be hand-counted)"] = (y, f)
    f = exact.copy(); f[int(np.argsort(exact)[M // 2])] = 3 * exact.max()
    cases["exact detector, one wild value"] = (y, f)
    y2 = y.copy(); y2[int(np.argsort(exact)[M // 2])] -= 3 * y.std()
    cases["exact detector, one gross error at a typical value"] = (y2, exact)
    cases["capped detector"] = (y, np.where(rng.random(M) < 0.85, 250.0, rng.uniform(10, 250, M)))
    res = {name: one_cell(yy, ff, n, rng, draws) for name, (yy, ff) in cases.items()}
    lo = 1 - ALPHA - 0.03
    checks = {
        "well-behaved detector": lambda r: abs(r["cov_ta_reg"] - 0.90) <= 0.03 and r["k"] <= 2,
        "5 wild detector values (all can be hand-counted)": lambda r: r["cov_reg"] < 0.85 and r["cov_ta_reg"] >= lo and r["ratio_ta_reg"] < 1,
        "9 wild detector values (more than can be hand-counted)": lambda r: r["cov_reg"] < 0.85 and r["cov_ta_reg"] > r["cov_reg"],  # partial fix only
        "exact detector, one wild value": lambda r: r["cov_reg"] < 0.85 and r["cov_ta_reg"] >= lo,
        "exact detector, one gross error at a typical value": lambda r: r["cov_reg"] < 0.85 and r["cov_ta_reg"] < 0.85 and r["cov_ta_full"] >= lo,
        "capped detector": lambda r: r["cov_ta_full"] >= lo and r["ratio_ta_full"] <= 1.02,
    }
    ok = True
    for name, r in res.items():
        good = bool(checks[name](r))
        ok &= good
        r.update(case=name, passed=good)
        print(f"synthetic, {name}: take-all images {r['k']}, coverage regression {r['cov_reg']:.3f} | take-all {r['cov_ta_reg']:.3f} | full {r['cov_ta_full']:.3f}; "
              f"ratio regression {r['ratio_reg']:.2f} | take-all {r['ratio_ta_reg']:.2f} | full {r['ratio_ta_full']:.2f}  {'ok' if good else 'FAIL'}")
    if out is not None:
        cols = ["case", "passed", "k"] + [f"{a}_{b}" for a in ("cov", "ratio") for b in LABELS]
        pd.DataFrame(list(res.values()))[cols].to_csv(out / "explore_design_synthetic.csv", index=False)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("eval_repo")
    ap.add_argument("radix_table")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if not synthetic_check(out):
        sys.exit("synthetic check failed")

    pim = pd.read_csv(pathlib.Path(args.eval_repo) / "results" / "tables" / "per_image_measurements.csv.gz")
    models = sorted(pim["model"].unique())
    split = make_split(pim, models)
    role = pd.MultiIndex.from_frame(pim[["dataset", "scientific_name"]]).map(split.set_index(["dataset", "scientific_name"])["role"])
    parts = []
    for r, label in (("development", "StomataBench development"), ("locked", "StomataBench held-out")):
        df = prepare(pim[role == r].reset_index(drop=True))
        parts.append(run(stomatabench_cells(df, models), NS, SEEDS[r]).assign(data=label))
    long = replicate_radix.load(args.radix_table)
    radix_top_error(long).to_csv(out / "explore_design_radix_top_error.csv", index=False)
    radix =((f"{trait} | {unit}", "RADIX", y, f) for trait, unit, y, f in replicate_radix.cells(long))
    parts.append(run(radix, (10, 20), SEEDS["radix"]).assign(data="RADIX"))
    mm = pd.concat(parts, ignore_index=True)
    mm.to_csv(out / "explore_design_means.csv", index=False)
    summ = summarise(mm)
    summ.to_csv(out / "explore_design_summary.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.float_format", "{:.3f}".format):
        print(summ.drop(columns=["cells_with_take_all", "cells_detector_off"]).to_string(index=False))


if __name__ == "__main__":
    main()
