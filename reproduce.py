#!/usr/bin/env python3
"""Regenerate every result table from StomataBench's released per-image table.

Usage:
    python reproduce.py PATH/TO/stomatabench_neurips_eval [--out regenerated] [--check results]

Steps: split -> pilot on development rows -> confirmation on locked rows -> sensitivity.
The estimators and the simulation harness live in sbuq.py, frozen for protocol v1.
With --check, every regenerated table is compared with the committed one.
"""
import argparse
import hashlib
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # find sbuq.py beside this script, also under PYTHONSAFEPATH
from sbuq import cp_jackknife_ratio, cp_signed, cp_split, prepare, run_means, run_per_image  # noqa: E402

SALT = "stomata-uq-split-v1"
SPLIT_SHA256 = "7c3baf4332e8a75da2e980f654a0284f85ad6743a42de43b9c906a8458d36c1c"
ALPHA = 0.10
PRED = "model_specific"  # each detector's own threshold, chosen on OD-Valid
TARGETS = ["T-MAWP L1 (same microscope)", "T-MAWP L2 (same microscope)", "T-MAWP L3 (same microscope)", "T-MAWP L4 (same microscope)",
           "T-DCWP (new microscope)", "T-MSWP (other lab + annotators)", "T-GSH (multi-source, monocots)"]


def make_split(pim, models):
    """Development/locked split of T-MSWP and T-GSH taxa by salted hash; metadata only."""
    one = pim[pim.model == models[0]]
    taxa = (one[one.is_scene_primary].groupby(["dataset", "scientific_name"])
            .agg(ood_level=("ood_level", "first"), n_img=("coco_image_id", "size"), n_density=("has_density", "sum")).reset_index())
    taxa["hash"] = [hashlib.sha256(f"{SALT}|{d}|{t}".encode()).hexdigest() for d, t in zip(taxa.dataset, taxa.scientific_name)]
    taxa["role"] = "development"
    for ds in ["T-MSWP", "T-GSH"]:
        order = taxa.loc[taxa.index[taxa.dataset == ds]].sort_values("hash").index
        taxa.loc[order[int(np.ceil(len(order) / 3)):], "role"] = "locked"
    return taxa[["dataset", "scientific_name", "ood_level", "n_img", "n_density", "role", "hash"]].sort_values(["dataset", "role", "ood_level", "scientific_name"])


def target_label(r):
    if r.dataset == "T-MAWP":
        return f"T-MAWP {r.ood_level} (same microscope)"
    return {"T-DCWP": "T-DCWP (new microscope)", "T-MSWP": "T-MSWP (other lab + annotators)", "T-GSH": "T-GSH (multi-source, monocots)"}.get(r.dataset, "OD-Valid")


def pilot_zero_shot(dev, models):
    """Coverage of intervals calibrated on OD-Valid, pooled by target group (pilot, development rows)."""
    dev = dev.copy()
    dev["target"] = dev.apply(target_label, axis=1)
    rng = np.random.default_rng(1)
    rows = []
    for pred in (PRED, "fixed_0p25"):
        for m in models:
            d = dev[dev.model == m]
            cal = d[d.dataset == "OD-Valid"]
            pc, yc = cal[pred].to_numpy(float), cal.gt_count.to_numpy(float)
            for scale in ("abs", "sqrt", "rel"):
                cv = []
                for _ in range(200):  # in-distribution reference: random halves of OD-Valid
                    perm = rng.permutation(len(cal))
                    a, b = perm[:69], perm[69:]
                    lo, hi = cp_split(pc[a], yc[a], pc[b], ALPHA, scale)
                    cv.append(np.mean((yc[b] >= lo) & (yc[b] <= hi)))
                rows.append(dict(pred=pred, model=m, scale=scale, target="OD-Valid (held-out half)", n=69, coverage=np.mean(cv), rel_width=np.nan, bias_pct=np.nan))
                for tg in TARGETS:
                    t = d[d.target == tg]
                    pt, yt = t[pred].to_numpy(float), t.gt_count.to_numpy(float)
                    lo, hi = cp_split(pc, yc, pt, ALPHA, scale)
                    rows.append(dict(pred=pred, model=m, scale=scale, target=tg, n=len(t), coverage=np.mean((yt >= lo) & (yt <= hi)),
                                     rel_width=np.mean(hi - lo) / yt.mean(), bias_pct=100 * (pt.sum() - yt.sum()) / yt.sum()))
    return pd.DataFrame(rows)


def criteria(cpi, cm):
    """The five pre-specified criteria of protocol v1, evaluated on locked units."""
    crit = []
    z = cpi[cpi.n == 0]
    pooled = z.assign(w=z.coverage * z.M).groupby(["dataset", "model"]).agg(w=("w", "sum"), M=("M", "sum"))
    pooled["coverage"] = pooled.w / pooled.M
    c1 = pooled.groupby("dataset").coverage.median()
    for d in ("T-MSWP", "T-GSH"):
        crit.append(dict(id="C1", quantity=f"median-detector coverage, {d}", value=c1[d], rule="< 0.85", passed=bool(c1[d] < 0.85)))
    v10 = cpi[(cpi.n == 10) & (cpi.method == "split")].coverage.mean()
    v20 = cpi[(cpi.n == 20) & (cpi.method == "jackknife+ ratio")].coverage.mean()
    crit.append(dict(id="C2", quantity="pooled coverage, n=10 split", value=v10, rule="0.88 to 0.93", passed=bool(0.88 <= v10 <= 0.93)))
    crit.append(dict(id="C2", quantity="pooled coverage, n=20 jackknife+", value=v20, rule="0.88 to 0.93", passed=bool(0.88 <= v20 <= 0.93)))
    for n in (10, 20):
        g = cm[cm.n == n]
        pc_ = g.cov_regression.mean()
        crit.append(dict(id="C3", quantity=f"pooled coverage, n={n}", value=pc_, rule="0.87 to 0.93", passed=bool(0.87 <= pc_ <= 0.93)))
        for d, v in g.groupby("dataset").cov_regression.mean().items():
            crit.append(dict(id="C3", quantity=f"coverage in {d}, n={n}", value=v, rule=">= 0.87", passed=bool(v >= 0.87)))
    g20 = cm[cm.n == 20]
    for mdl in ("GDINO-SB", "SAM3-OD"):
        r_ = g20[(g20.dataset == "T-MSWP") & (g20.model == mdl)].ratio_regression.median()
        crit.append(dict(id="C4", quantity=f"median half-width ratio, {mdl}, T-MSWP", value=r_, rule="<= 0.85", passed=bool(r_ <= 0.85)))
    rho = stats.spearmanr(g20.ratio_regression, np.sqrt(1 - g20.pearson_r.clip(-1, 1) ** 2)).statistic
    crit.append(dict(id="C5", quantity="Spearman, ratio vs sqrt(1-r^2)", value=rho, rule=">= 0.9", passed=bool(rho >= 0.9)))
    return pd.DataFrame(crit)


def sensitivity(locked, dev, models, cm, methods):
    """Pre-specified sensitivity analyses: 95% level, fixed 0.25 threshold, five hand counts."""
    sens = []

    def mean_rows(tag, mm):
        for n, g in mm.groupby("n"):
            sens.append(dict(analysis=tag, quantity=f"species-mean coverage, n={n}", cells=len(g), value=g.cov_regression.mean(), note=""))
            for mdl in ("GDINO-SB", "SAM3-OD"):
                r_ = g[(g.dataset == "T-MSWP") & (g.model == mdl)].ratio_regression
                sens.append(dict(analysis=tag, quantity=f"median half-width ratio, {mdl}, T-MSWP, n={n}", cells=len(r_), value=r_.median(), note=""))
            sens.append(dict(analysis=tag, quantity=f"median half-width ratio, all detectors, T-MSWP, n={n}", cells=int((g.dataset == "T-MSWP").sum()),
                             value=g[g.dataset == "T-MSWP"].ratio_regression.median(), note=""))

    def summarise(tag, pi, mm):
        for (n, meth), g in pi[pi.n > 0].groupby(["n", "method"]):
            fin = g[g.frac_inf == 0]
            sens.append(dict(analysis=tag, quantity=f"per-image coverage, n={n}, {meth}", cells=len(g), value=g.coverage.mean() if len(fin) else np.nan,
                             note=f"finite in {len(fin)} of {len(g)} cells"))
        z = pi[pi.n == 0]
        pooled = z.assign(w=z.coverage * z.M).groupby(["dataset", "model"]).agg(w=("w", "sum"), M=("M", "sum"))
        for d, v in (pooled.w / pooled.M).groupby("dataset").median().items():
            sens.append(dict(analysis=tag, quantity=f"validation-calibrated coverage, {d}, median detector", cells=15, value=v, note=""))
        mean_rows(tag, mm)

    summarise("95% level", run_per_image(locked, dev, models, PRED, 0.05, (20, 50), 50, 22, methods), run_means(locked, models, PRED, 0.05, (10, 20, 50), 400, 23))
    summarise("fixed 0.25 threshold", run_per_image(locked, dev, models, "fixed_0p25", ALPHA, (10, 20, 50), 50, 32, methods),
              run_means(locked, models, "fixed_0p25", ALPHA, (10, 20, 50), 400, 33))
    mean_rows("n = 5", run_means(locked, models, PRED, ALPHA, (5,), 400, 43))
    mean_rows("main (90%, validation threshold)", cm)
    return pd.DataFrame(sens)


def compare(new, ref_path):
    """Largest relative difference between a regenerated table and the committed one."""
    ref = pd.read_csv(ref_path, float_precision="round_trip")
    if list(new.columns) != list(ref.columns) or len(new) != len(ref):
        return False, "shape or columns differ"
    worst = 0.0
    for c in ref.columns:
        a, b = new[c].to_numpy(), ref[c].to_numpy()
        if ref[c].dtype.kind in "fiu" and new[c].dtype.kind in "fiu":
            a, b = a.astype(float), b.astype(float)
            if not ((np.isnan(a) == np.isnan(b)).all() and (np.isinf(a) == np.isinf(b)).all()):
                return False, f"missing or infinite values differ in {c}"
            ok = np.isfinite(a) & np.isfinite(b)
            if ok.any():
                worst = max(worst, float(np.max(np.abs(a[ok] - b[ok]) / np.maximum(np.abs(b[ok]), 1e-12))))
        elif not (pd.Series(a).fillna("").astype(str).to_numpy() == pd.Series(b).fillna("").astype(str).to_numpy()).all():
            return False, f"text differs in {c}"
    return worst < 1e-8, f"largest relative difference {worst:.1e}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("eval_repo", help="path to a clone of github.com/gummi001/stomatabench_neurips_eval")
    ap.add_argument("--out", default="regenerated", help="folder for the regenerated tables")
    ap.add_argument("--check", default=None, help="folder of committed tables to compare against (for example: results)")
    args = ap.parse_args()
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    pim = pd.read_csv(pathlib.Path(args.eval_repo) / "results" / "tables" / "per_image_measurements.csv.gz")
    models = sorted(pim["model"].unique())
    tables = {}

    split = make_split(pim, models)
    split.to_csv(out / "split_v1.csv", index=False)
    sha = hashlib.sha256((out / "split_v1.csv").read_bytes()).hexdigest()
    print("split sha256", sha, "(matches protocol v1)" if sha == SPLIT_SHA256 else "(DIFFERS from protocol v1)")
    role = pd.MultiIndex.from_frame(pim[["dataset", "scientific_name"]]).map(split.set_index(["dataset", "scientific_name"])["role"])
    dev = prepare(pim[role == "development"].reset_index(drop=True))
    locked = prepare(pim[role == "locked"].reset_index(drop=True))
    del pim

    # pilot, development rows only
    all3 = {"split": cp_split, "signed": cp_signed, "jackknife+ ratio": cp_jackknife_ratio}
    tables["pilot_zero_shot_coverage.csv"] = pilot_zero_shot(dev, models)
    tables["pilot_few_shot_intervals.csv"] = run_per_image(dev, dev, models, PRED, ALPHA, (10, 20, 50), 50, 2, all3)
    tables["pilot_group_mean_intervals.csv"] = run_means(dev, models, PRED, ALPHA, (5, 10, 20, 50), 400, 3)
    print(f"pilot done ({time.time() - t0:.0f} s)")

    # confirmation, locked rows, protocol v1
    methods = {"split": cp_split, "jackknife+ ratio": cp_jackknife_ratio}
    cpi = run_per_image(locked, dev, models, PRED, ALPHA, (10, 20, 50), 50, 12, methods)
    cm = run_means(locked, models, PRED, ALPHA, (10, 20, 50), 400, 13)
    crit = criteria(cpi, cm)
    tables["confirm_per_image.csv"], tables["confirm_species_means.csv"], tables["confirm_criteria.csv"] = cpi, cm, crit
    print(crit.assign(value=crit.value.round(4)).to_string(index=False))
    print(f"confirmation done ({time.time() - t0:.0f} s)")

    tables["confirm_sensitivity.csv"] = sensitivity(locked, dev, models, cm, methods)
    print(f"sensitivity done ({time.time() - t0:.0f} s)")

    for name, df in tables.items():
        df.to_csv(out / name, index=False)

    if args.check:
        failed = sha != SPLIT_SHA256
        for name in tables:
            ok, msg = compare(pd.read_csv(out / name, float_precision="round_trip"), pathlib.Path(args.check) / name)
            failed |= not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}: {msg}")
        print("REPRODUCED" if not failed else "NOT REPRODUCED")
        sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
