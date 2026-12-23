"""Exploratory design rules for species means. Not part of PROTOCOL_v1.

Two rules, both decided from detector values and the number of hand counts alone:

take_all    hand-count the images with the most extreme detector values for certain,
            and draw the remaining hand counts at random from the other images.
gain_floor  never report an interval narrower than a set fraction of the interval
            from hand counts alone.

See results/REPORT_design.md for what they are meant to fix and how they did.
"""
import numpy as np

from sbuq import batch_mean_cis
from sbuq_guards import E_MAX, excess_leverage, leverage_factor

Z_MAX = 3.5     # a detector value this many robust standard deviations from the median counts as extreme
K_SHARE = 0.25  # at most this share of the hand counts goes to extreme images


def robust_z(f):
    """Distance of each detector value from the median, in robust standard deviations."""
    f = np.asarray(f, float)
    dev = np.abs(f - np.median(f))
    mad = np.median(dev)
    scale = mad / 0.6745 if mad > 0 else dev.mean() * 1.2533  # fall back to the mean deviation when half the values are equal
    return dev / scale if scale > 0 else np.zeros_like(dev)


def take_all(f, n):
    """Positions of the images to hand-count for certain, most extreme detector values first."""
    z = robust_z(f)
    k = min(int((z > Z_MAX).sum()), int(K_SHARE * n))
    return np.sort(np.argsort(-z, kind="stable")[:k])


def gain_floor(n, alpha):
    """Smallest half-width ratio that n hand counts can support.

    If a share p of images carries a gross detector error, n random hand counts all miss it with
    probability (1 - p)^n. That stays above alpha for p up to 1 - alpha^(1/n). If the detector is
    useless on that share and exact elsewhere, the true half-width ratio is about sqrt(p).
    """
    return float(np.sqrt(1 - alpha ** (1 / n)))


def batch_design_cis(y, f, n, B, rng, alpha):
    """B draws of the take-all design for one unit: n hand counts in total out of M images.

    Returns the number of take-all images, the excess leverage among the other images, and
    (estimate, half-width) arrays for three ways of handling the other images:
      rest_classical   hand counts alone
      rest_regression  regression estimator with jackknife variance
      full             regression with the gain floor; None if leverage among the other images is
                       still high, in which case the design is dropped and all n hand counts are
                       drawn at random and used alone
    """
    y = np.asarray(y, float)
    f = np.asarray(f, float)
    M = len(y)
    T = take_all(f, n)
    k = len(T)
    rest = np.setdiff1d(np.arange(M), T)
    yr, fr = y[rest], f[rest]
    m, w = n - k, (M - k) / M
    idx = np.argsort(rng.random((B, M - k)), axis=1)[:, :m]
    (c, hc), _, (rg, hr), _ = batch_mean_cis(yr, fr, idx, alpha)
    known = y[T].sum() / M
    e = excess_leverage(leverage_factor(fr, idx), m)
    use = bool(e <= E_MAX)
    full = (known + w * rg, w * np.maximum(hr, gain_floor(m, alpha) * hc)) if use else None
    return dict(k=k, excess_leverage=e, use_detector=use, rest_classical=(known + w * c, w * hc),
                rest_regression=(known + w * rg, w * hr), full=full)
