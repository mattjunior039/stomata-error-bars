#!/usr/bin/env python3
"""Pre-specified replication on RADIX root-anatomy traits. Protocol: PROTOCOL_radix_v1.md.

usage: python replicate_radix.py "PATH/TO/radix/figures/figure4/GT&PRED.csv" [--out results]

The table holds, for 185 test samples, each trait measured from the expert annotation (GT_*)
and from RADIX's predicted masks (Pred_*). Units are species. Estimators come from sbuq.py
(frozen) and sbuq_guards.py, unchanged. Writes radix_species_means.csv, radix_per_image.csv,
radix_criteria.csv and radix_sensitivity.csv.
"""
import argparse
import hashlib
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from sbuq import batch_mean_cis, cp_split  # noqa: E402
from sbuq_guards import E_MAX, excess_leverage, leverage_factor  # noqa: E402

TABLE_SHA256 = "eebe96c2c39faa79483048acb1ef9af08555d92923d2fb0b0ebfffd5c0f5512f"
ALPHA = 0.10
NS = (10, 20)
TRAITS = ["aerenchyma_ratio", "exodermis_TRITC", "exodermis_FITC", "endodermis_TRITC", "endodermis_FITC"]
SEEDS = dict(means=201, per_image=202, means_95=203, per_image_95=204, means_n5=205)


def load(path):
    """Long table: one row per sample and trait with the annotated value y and the predicted value f."""
    t = pd.read_csv(path)
    parts = []
    for tr in TRAITS:
        d = t[["species", f"GT_{tr}", f"Pred_{tr}"]].dropna()
        parts.append(pd.DataFrame({"trait": tr, "unit": d["species"].to_numpy(), "y": d[f"GT_{tr}"].to_numpy(float), "f": d[f"Pred_{tr}"].to_numpy(float)}))
    return pd.concat(parts, ignore_index=True)


def cells(long, min_M=20):
    for (trait, unit), g in long.groupby(["trait", "unit"], sort=True):
        if len(g) >= min_M:
            yield trait, unit, g.y.to_numpy(float), g.f.to_numpy(float)


def run_means(long, alpha, ns, B, seed):
    """Species-mean intervals from n annotated samples plus predictions on all M: coverage, width, leverage, guard."""
    rng = np.random.default_rng(seed)
    rows = []
    for trait, unit, y, f in cells(long):
        M = len(y)
        truth = y.mean()
        r = np.corrcoef(y, f)[0, 1] if f.std() > 0 and y.std() > 0 else 0.0
        for n in ns:
            if n > 0.5 * M:
                continue
            idx = np.argsort(rng.random((B, M)), axis=1)[:, :n]
            (c, hc), _, (rg, hr), _ = batch_mean_cis(y, f, idx, alpha)
            a = leverage_factor(f, idx)
            e = excess_leverage(a, n)
            use = bool(e <= E_MAX)
            est, hw = (rg, hr) if use else (c, hc)
            law1 = np.sqrt(1 - min(r * r, 1.0))
            tq = stats.t.ppf(1 - alpha / 2, n - 2) / stats.t.ppf(1 - alpha / 2, n - 1)
            rows.append(dict(trait=trait, unit=unit, M=M, n=n, truth=truth, pearson_r=r, naive_bias_pct=100 * (f.mean() - truth) / truth,
                             leverage_A=a, excess_leverage=e, use_detector=use,
                             cov_classical=np.mean(np.abs(c - truth) <= hc), cov_regression=np.mean(np.abs(rg - truth) <= hr),
                             cov_guarded=np.mean(np.abs(est - truth) <= hw), ratio_regression=hr.mean() / hc.mean(), ratio_guarded=hw.mean() / hc.mean(),
                             law_r=law1, law_r_and_A=law1 * np.sqrt(a) * tq))
    return pd.DataFrame(rows)


def run_per_image(long, alpha, ns, B, seed, test_cap=150, min_test=10):
    """Per-sample split conformal intervals on the absolute error: calibrated on the other species, and on n samples of the same species."""
    rng = np.random.default_rng(seed)
    rows = []
    for trait, unit, y, f in cells(long):
        M = len(y)
        o = long[(long.trait == trait) & (long.unit != unit)]
        lo, hi = cp_split(o.f.to_numpy(float), o.y.to_numpy(float), f, alpha, "abs")
        rows.append(dict(trait=trait, unit=unit, M=M, n=0, method="other species", n_cal=len(o), coverage=np.mean((y >= lo) & (y <= hi)), rel_width=np.mean(hi - lo) / y.mean()))
        for n in ns:
            if M - n < min_test:
                continue
            cov, wid = [], []
            for _ in range(B):
                perm = rng.permutation(M)
                ci, ti = perm[:n], perm[n:n + test_cap]
                lo, hi = cp_split(f[ci], y[ci], f[ti], alpha, "abs")
                cov.append(np.mean((y[ti] >= lo) & (y[ti] <= hi)))
                wid.append(np.mean(hi - lo) / y.mean())
            rows.append(dict(trait=trait, unit=unit, M=M, n=n, method="same species", n_cal=n, coverage=np.mean(cov), rel_width=np.mean(wid)))
    return pd.DataFrame(rows)


def criteria(mm, pi):
    """The five pre-specified checks of PROTOCOL_radix_v1.md."""
    rows = []

    def add(cid, quantity, value, rule, passed):
        rows.append(dict(id=cid, quantity=quantity, value=float(value), rule=rule, passed=bool(passed)))

    for n in NS:
        v = mm[mm.n == n].cov_regression.mean()
        add("R1", f"mean coverage of species-mean intervals, n={n}", v, "0.87 to 0.93", 0.87 <= v <= 0.93)
    g = mm[mm.n == 10]
    v = g.ratio_regression.median()
    add("R2", "median half-width ratio over cells, n=10", v, "<= 0.85", v <= 0.85)
    q = g.ratio_regression / g.law_r_and_A
    add("R3", "median observed / predicted half-width ratio, n=10", q.median(), "0.90 to 1.25", 0.90 <= q.median() <= 1.25)
    share = np.mean(np.abs(np.log(q)) <= np.log(1.5))
    add("R3", "share of cells within a factor 1.5 of the prediction, n=10", share, ">= 0.90", share >= 0.90)
    v = g.cov_guarded.mean()
    add("R4", "mean coverage with the leverage guard, n=10", v, "0.87 to 0.93", 0.87 <= v <= 0.93)
    bad = int(((~g.use_detector) & (g.ratio_regression < 0.95)).sum())
    add("R4", "cells turned off although the prediction was helping, n=10", bad, "= 0", bad == 0)
    for n in NS:
        v = pi[(pi.n == n) & (pi.method == "same species")].coverage.mean()
        add("R5", f"mean per-sample coverage, calibrated on n={n} of the same species", v, "0.88 to 0.93", 0.88 <= v <= 0.93)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("--out", default="results")
    ap.add_argument("--synthetic", action="store_true", help="skip the table hash check (for testing the script on made-up data)")
    args = ap.parse_args()
    sha = hashlib.sha256(pathlib.Path(args.table).read_bytes()).hexdigest()
    if not args.synthetic and sha != TABLE_SHA256:
        sys.exit(f"table sha256 {sha} differs from the protocol's {TABLE_SHA256}")
    print("table sha256", sha, "(synthetic run)" if args.synthetic else "(matches the protocol)")
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    long = load(args.table)
    mm = run_means(long, ALPHA, NS, 400, SEEDS["means"])
    pi = run_per_image(long, ALPHA, NS, 50, SEEDS["per_image"])
    crit = criteria(mm, pi)

    sens = []
    m95 = run_means(long, 0.05, NS, 400, SEEDS["means_95"])
    p95 = run_per_image(long, 0.05, (20,), 50, SEEDS["per_image_95"])
    m5 = run_means(long, ALPHA, (5,), 400, SEEDS["means_n5"])
    for tag, m in (("95% level", m95), ("n = 5", m5)):
        for n, g in m.groupby("n"):
            sens.append(dict(analysis=tag, quantity=f"mean coverage of species-mean intervals, n={n}", cells=len(g), value=g.cov_regression.mean()))
            sens.append(dict(analysis=tag, quantity=f"median half-width ratio, n={n}", cells=len(g), value=g.ratio_regression.median()))
    g = p95[p95.method == "same species"]
    sens.append(dict(analysis="95% level", quantity="mean per-sample coverage, n=20 of the same species", cells=len(g), value=g.coverage.mean()))
    sens = pd.DataFrame(sens)

    for name, df in (("radix_species_means.csv", mm), ("radix_per_image.csv", pi), ("radix_criteria.csv", crit), ("radix_sensitivity.csv", sens)):
        df.to_csv(out / name, index=False)
    print(crit.assign(value=crit.value.round(4)).to_string(index=False))
    print("ALL CHECKS PASSED" if crit.passed.all() else "SOME CHECKS FAILED")


if __name__ == "__main__":
    main()
