#!/usr/bin/env python3
"""Check the estimators in sbuq.py on synthetic data with known truth.

Run before trusting any result:  python synthetic_checks.py
Exits non-zero if a coverage check fails.
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # find sbuq.py beside this script, also under PYTHONSAFEPATH
from sbuq import cp_jackknife_ratio, cp_signed, cp_split, mean_classical, mean_pp_jack  # noqa: E402

ALPHA = 0.10
rng = np.random.default_rng(20261221)


def synth(n, beta=0.7):
    """Detector count p; truth y = Poisson(p / beta * lognormal noise): the detector undercounts by the factor beta."""
    p = rng.gamma(4.0, 8.0, n).round()
    y = rng.poisson(p / beta * np.exp(rng.normal(0, 0.15, n)))
    return p.astype(float), y.astype(float)


def gauss(M):
    f = rng.normal(30, 8, M)
    return f, 1.4 * f + rng.normal(0, 5, M)


def overcount(M):
    y = rng.poisson(rng.gamma(4.0, 8.0, M)).astype(float)
    return np.round(2.0 * y * np.exp(rng.normal(0, 0.15, M))), y


def per_image():
    print("A. per-image intervals, calibration and test from one distribution (90% target; jackknife+ guarantee 80%)")
    reps, ntest = 4000, 20
    for n in (9, 10, 19, 20, 50):
        cov = {k: [] for k in ("split", "signed", "jackknife+")}
        for _ in range(reps):
            pc, yc = synth(n)
            pt, yt = synth(ntest)
            for k, fn in (("split", cp_split), ("signed", cp_signed), ("jackknife+", cp_jackknife_ratio)):
                lo, hi = fn(pc, yc, pt, ALPHA)
                cov[k].append(np.mean((yt >= lo) & (yt <= hi)))
        m = {k: float(np.mean(v)) for k, v in cov.items()}
        print(f"   n={n:>2}  split {m['split']:.3f} (expected {np.ceil((n + 1) * (1 - ALPHA)) / (n + 1):.3f})  signed {m['signed']:.3f}  jackknife+ {m['jackknife+']:.3f}")
        slack = 3 * np.sqrt(0.09 / (reps * ntest)) + 0.01
        assert m["split"] >= 1 - ALPHA - slack, "split conformal under-covers"
        assert n < 19 or m["signed"] >= 1 - ALPHA - slack, "signed conformal under-covers"
        assert m["jackknife+"] >= 1 - 2 * ALPHA - slack, "jackknife+ below its guarantee"
    cov = []
    for _ in range(2000):
        pc, yc = synth(50, beta=0.9)
        pt, yt = synth(ntest, beta=0.6)
        lo, hi = cp_split(pc, yc, pt, ALPHA)
        cov.append(np.mean((yt >= lo) & (yt <= hi)))
    print(f"B. calibration on a different detector bias than the test set: coverage {np.mean(cov):.3f} (expected to fail)")
    assert np.mean(cov) < 0.6


def means(gen, label, M=200, reps=4000):
    rows = []
    for n in (5, 10, 20, 50):
        c = cc = 0
        wj = wc = 0.0
        for _ in range(reps):
            f, y = gen(M)
            truth = y.mean()
            i = rng.choice(M, n, replace=False)
            _, lo, hi, _ = mean_pp_jack(y[i], f[i], f, ALPHA)
            c += lo <= truth <= hi
            wj += hi - lo
            _, lo, hi = mean_classical(y[i], M, ALPHA)
            cc += lo <= truth <= hi
            wc += hi - lo
        rows.append(dict(n=n, coverage_regression=c / reps, coverage_hand_counts_alone=cc / reps, width_ratio=wj / wc))
    df = pd.DataFrame(rows)
    print(f"C. species-mean interval, {label}:")
    print(df.round(3).to_string(index=False))
    assert (df.coverage_regression > 0.87).all(), f"regression estimator under-covers ({label})"
    return df


if __name__ == "__main__":
    per_image()
    means(gauss, "Gaussian population, detector biased but correlated")
    means(lambda M: synth(M), "skewed counts, detector undercounts by 30%")
    means(overcount, "detector overcounts twofold")
    print("all synthetic checks passed")
