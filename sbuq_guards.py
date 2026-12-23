"""Exploratory guards for the two known defects of protocol v1. Not part of the frozen protocol.

Both guards decide from detector output alone, never from a hand count, so the coverage
arguments of the underlying intervals are untouched.
"""
import numpy as np

from sbuq import cp_jackknife_ratio, cp_split

E_MAX = 1.10  # largest excess leverage at which the detector is still used for a species mean


def cp_guarded(p_cal, y_cal, p_test, alpha, scale="sqrt"):
    """Jackknife+ ratio interval when detector boxes are not scarce, split conformal otherwise.

    Boxes are scarce when the n + 1 detector counts (calibration images and the new image),
    with the two largest set aside, sum to less than n. The rule treats all n + 1 images alike,
    so they stay exchangeable, and it guarantees every leave-one-out slope a denominator of at least n.
    """
    n = len(p_cal)
    lo_s, hi_s = cp_split(p_cal, y_cal, p_test, alpha, scale)
    lo_j, hi_j = cp_jackknife_ratio(p_cal, y_cal, p_test, alpha, scale)
    top2 = np.sort(p_cal)[-2:] if n >= 2 else np.array([0.0, p_cal.max()])
    # the two largest of the n + 1 counts, for each new image
    a = np.maximum(top2[1], p_test)
    b = np.where(p_test >= top2[1], top2[1], np.maximum(top2[0], p_test))
    use = (p_cal.sum() + p_test - a - b) >= n
    return np.where(use, lo_j, lo_s), np.where(use, hi_j, hi_s)


def leverage_factor(f, idx):
    """A_n: variance of the regression estimator relative to its large-sample value.

    f holds the detector densities of all M images and idx the B x n sampled positions.
    A_n = mean over draws of 1 + n (Fbar - fbar_S)^2 / (fpc S_ff). No hand count enters.
    For normally distributed f it equals 1 + 1/(n - 3).
    """
    M = len(f)
    n = idx.shape[1]
    fpc = max(1 - n / M, 1e-12)
    fs = f[idx]
    d = f.mean() - fs.mean(1)
    sff = ((fs - fs.mean(1, keepdims=True)) ** 2).sum(1)
    ok = sff > 1e-12
    return float(1 + np.where(ok, n * d ** 2 / (fpc * np.where(ok, sff, 1)), 0.0).mean())


def excess_leverage(a_n, n):
    """E = A_n over its value for a normal detector, 1 + 1/(n - 3). Needs n >= 5."""
    return a_n / (1 + 1 / (n - 3))


def use_detector(f, n, B=400, seed=0):
    """Decide before any hand counting whether to use the detector for a species mean at this n."""
    rng = np.random.default_rng(seed)
    idx = np.argsort(rng.random((B, len(f))), axis=1)[:, :n]
    return excess_leverage(leverage_factor(f, idx), n) <= E_MAX
