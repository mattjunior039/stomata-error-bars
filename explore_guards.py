#!/usr/bin/env python3
"""Exploratory test of the guards in sbuq_guards.py. Not confirmatory: the held-out species were already open.

usage: python explore_guards.py PATH/TO/stomatabench_neurips_eval [--out results]

Uses the same loops, seeds and random draws as reproduce.py, so the unguarded columns equal the
protocol v1 tables. Writes explore_guards_per_image.csv, explore_guards_means.csv and
explore_guards_summary.csv.
"""
import argparse
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from reproduce import ALPHA, PRED, make_split  # noqa: E402
from sbuq import batch_mean_cis, cp_jackknife_ratio, cp_split, prepare, run_per_image  # noqa: E402
from sbuq_guards import E_MAX, cp_guarded, excess_leverage, leverage_factor  # noqa: E402

NS = (10, 20, 50)
SEEDS = {"development": dict(per_image=2, means=3, means_ns=(5, 10, 20, 50)), "locked": dict(per_image=12, means=13, means_ns=NS)}


def means_with_guard(df, models, ns, B, seed, min_M=20):
    """sbuq.run_means with the same random stream, plus the leverage factor and the guarded choice."""
    rng = np.random.default_rng(seed)
    dd = df[df.has_density].copy()
    dd["pred_density"] = dd[PRED] / dd.image_area_mm2
    sz = dd[dd.model == models[0]].groupby(["dataset", "stratum"]).size().rename("M").reset_index()
    rows = []
    for _, st in sz[sz.M >= min_M].reset_index(drop=True).iterrows():
        for mdl in models:
            g = dd[(dd.model == mdl) & (dd.stratum == st.stratum)]
            y = g.gt_density_per_mm2.to_numpy(float)
            f = g.pred_density.to_numpy(float)
            M = len(y)
            truth = y.mean()
            r = np.corrcoef(y, f)[0, 1] if f.std() > 0 and y.std() > 0 else 0.0
            for n in ns:
                if n > 0.5 * M:
                    continue
                idx = np.argsort(rng.random((B, M)), axis=1)[:, :n]
                (c, hc), _, (rg, hr), _ = batch_mean_cis(y, f, idx, ALPHA)
                a = leverage_factor(f, idx)
                e = excess_leverage(a, n)
                use = bool(e <= E_MAX)
                est, hw = (rg, hr) if use else (c, hc)
                law1 = np.sqrt(1 - min(r * r, 1.0))
                rows.append(dict(dataset=st.dataset, stratum=st.stratum, model=mdl, M=M, n=n, pearson_r=r, leverage_A=a, excess_leverage=e,
                                 use_detector=use, cov_classical=np.mean(np.abs(c - truth) <= hc), cov_regression=np.mean(np.abs(rg - truth) <= hr),
                                 cov_guarded=np.mean(np.abs(est - truth) <= hw), ratio_regression=hr.mean() / hc.mean(), ratio_guarded=hw.mean() / hc.mean(),
                                 law_r=law1, law_r_and_A=law1 * np.sqrt(a) * stats.t.ppf(1 - ALPHA / 2, n - 2) / stats.t.ppf(1 - ALPHA / 2, n - 1)))
    return pd.DataFrame(rows)


def synthetic_check():
    """Coverage of the guarded per-image interval when most images get no boxes, and of the guarded mean under a capped detector."""
    rng = np.random.default_rng(20261222)
    cov, wild = [], 0
    for _ in range(4000):
        y = rng.poisson(20, 40).astype(float)
        p = np.where(rng.random(40) < 0.75, 0.0, rng.poisson(y * 0.8))
        lo, hi = cp_guarded(p[:10], y[:10], p[10:], ALPHA)
        cov.append(np.mean((y[10:] >= lo) & (y[10:] <= hi)))
        wild += int(np.max(hi - lo) > 1e4)
    ok1 = np.mean(cov) >= 1 - ALPHA - 0.01 and wild == 0
    print(f"synthetic, sparse detector: guarded coverage {np.mean(cov):.3f}, draws with absurd width {wild}  {'ok' if ok1 else 'FAIL'}")
    M, n = 400, 10
    y = rng.gamma(16, 8, M)
    cases = {"capped detector": np.where(rng.random(M) < 0.85, 250.0, rng.uniform(10, 250, M)),  # at its cap on 85% of images
             "well-behaved detector": 0.7 * y + rng.normal(0, 20, M)}
    ok2 = True
    for name, f in cases.items():
        idx = np.argsort(rng.random((4000, M)), axis=1)[:, :n]
        (c, hc), _, (rg, hr), _ = batch_mean_cis(y, f, idx, ALPHA)
        e = excess_leverage(leverage_factor(f, idx), n)
        est, hw = (rg, hr) if e <= E_MAX else (c, hc)
        covg = np.mean(np.abs(est - y.mean()) <= hw)
        want_off = name == "capped detector"
        ok = (e > E_MAX) == want_off and covg >= 1 - ALPHA - 0.02
        ok2 &= ok
        print(f"synthetic, {name}: excess leverage {e:.2f}, unguarded width ratio {hr.mean() / hc.mean():.2f}, "
              f"guard turns detector {'off' if e > E_MAX else 'on'}, guarded coverage {covg:.3f}  {'ok' if ok else 'FAIL'}")
    return ok1 and ok2


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("eval_repo")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if not synthetic_check():
        sys.exit("synthetic check failed")

    pim = pd.read_csv(pathlib.Path(args.eval_repo) / "results" / "tables" / "per_image_measurements.csv.gz")
    models = sorted(pim["model"].unique())
    split = make_split(pim, models)
    role = pd.MultiIndex.from_frame(pim[["dataset", "scientific_name"]]).map(split.set_index(["dataset", "scientific_name"])["role"])
    parts = {r: prepare(pim[role == r].reset_index(drop=True)) for r in ("development", "locked")}
    dev = parts["development"]
    methods = {"split": cp_split, "jackknife+ ratio": cp_jackknife_ratio, "guarded": cp_guarded}

    pi, mm = [], []
    for r, df in parts.items():
        s = SEEDS[r]
        t = run_per_image(df, dev, models, PRED, ALPHA, NS, 50, s["per_image"], methods)  # methods share each draw, so adding one keeps the stream
        pi.append(t[t.n > 0].assign(role=r))
        m = means_with_guard(df, models, s["means_ns"], 400, s["means"])
        mm.append(m[m.n.isin(NS)].assign(role=r))
    pi = pd.concat(pi, ignore_index=True)
    mm = pd.concat(mm, ignore_index=True)
    pi.to_csv(out / "explore_guards_per_image.csv", index=False)
    mm.to_csv(out / "explore_guards_means.csv", index=False)

    rows = []
    for (r, n, meth), g in pi.groupby(["role", "n", "method"]):
        wild = (g.rel_width > 20) | ~np.isfinite(g.rel_width)
        rows.append(dict(part="per-image", role=r, n=n, group=meth, cells=len(g), coverage=g.coverage.mean(), median_width=g.rel_width.median(),
                         max_width=g.rel_width.max(), cells_wider_than_20x=int(wild.sum()), flagged=np.nan, flagged_that_helped=np.nan,
                         spearman_law_r=np.nan, spearman_law_r_and_A=np.nan, worst_error_law_r=np.nan, worst_error_law_r_and_A=np.nan))
    for (r, n), g in mm.groupby(["role", "n"]):
        fl = ~g.use_detector
        for name, cov, ratio in (("regression, unguarded", g.cov_regression, g.ratio_regression), ("guarded", g.cov_guarded, g.ratio_guarded)):
            rows.append(dict(part="species mean", role=r, n=n, group=name, cells=len(g), coverage=cov.mean(), median_width=ratio.median(), max_width=ratio.max(),
                             cells_wider_than_20x=np.nan, flagged=int(fl.sum()), flagged_that_helped=int((g[fl].ratio_regression < 0.95).sum()),
                             spearman_law_r=stats.spearmanr(g.ratio_regression, g.law_r).statistic,
                             spearman_law_r_and_A=stats.spearmanr(g.ratio_regression, g.law_r_and_A).statistic,
                             worst_error_law_r=float(np.exp(np.abs(np.log(g.ratio_regression / g.law_r)).max())),
                             worst_error_law_r_and_A=float(np.exp(np.abs(np.log(g.ratio_regression / g.law_r_and_A)).max()))))
    summ = pd.DataFrame(rows)
    summ.to_csv(out / "explore_guards_summary.csv", index=False)
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
