"""Interval estimators for automated stomatal counts and densities (frozen for protocol v1)."""
import numpy as np, pandas as pd
from scipy import stats

# ---------- per-image conformal intervals for counts ----------
def conformal_q(scores, alpha):
    """ceil((n+1)(1-alpha))-th smallest score; +inf when the calibration set is too small."""
    s = np.sort(np.asarray(scores, float)); n = len(s)
    k = int(np.ceil((n + 1) * (1 - alpha)))
    return np.inf if k > n else s[k - 1]

SCALES = {"abs": lambda p: np.ones_like(np.asarray(p, float)),
          "sqrt": lambda p: np.sqrt(np.asarray(p, float) + 1.0),
          "rel": lambda p: np.asarray(p, float) + 1.0}

def cp_split(p_cal, y_cal, p_test, alpha, scale="sqrt"):
    """Split conformal, symmetric around the raw prediction. Marginal coverage >= 1-alpha."""
    sc = SCALES[scale]
    q = conformal_q(np.abs(y_cal - p_cal) / sc(p_cal), alpha)
    return np.maximum(p_test - q * sc(p_test), 0.0), p_test + q * sc(p_test)

def cp_signed(p_cal, y_cal, p_test, alpha, scale="sqrt"):
    """Two one-sided conformal bounds on the signed residual. Coverage >= 1-alpha; finite only if n >= 2/alpha - 1."""
    sc = SCALES[scale]
    r = (y_cal - p_cal) / sc(p_cal)
    q_hi = conformal_q(r, alpha / 2); q_lo = -conformal_q(-r, alpha / 2)
    return np.maximum(p_test + q_lo * sc(p_test), 0.0), p_test + q_hi * sc(p_test)

def cp_jackknife_ratio(p_cal, y_cal, p_test, alpha, scale="sqrt"):
    """Jackknife+ around a leave-one-out ratio recalibration y ~ beta*p. Guarantee >= 1-2*alpha."""
    sc = SCALES[scale]; n = len(p_cal)
    k_hi = int(np.ceil((1 - alpha) * (n + 1))); k_lo = int(np.floor(alpha * (n + 1)))
    if k_hi > n or k_lo < 1:
        return np.zeros(len(p_test)), np.full(len(p_test), np.inf)
    beta = (y_cal.sum() - y_cal) / np.maximum(p_cal.sum() - p_cal, 1e-9)
    R = np.abs(y_cal - beta * p_cal) / sc(p_cal)
    mu = beta[None, :] * p_test[:, None]; w = R[None, :] * sc(p_test)[:, None]
    lo = np.sort(mu - w, axis=1)[:, k_lo - 1]; hi = np.sort(mu + w, axis=1)[:, k_hi - 1]
    return np.maximum(lo, 0.0), hi

# ---------- group-mean intervals (finite population of M images, n hand-counted) ----------
def mean_classical(y_lab, M, alpha):
    n = len(y_lab); est = y_lab.mean()
    se = np.sqrt(max(1 - n / M, 0) * y_lab.var(ddof=1) / n)
    t = stats.t.ppf(1 - alpha / 2, n - 1)
    return est, est - t * se, est + t * se

def mean_pp_jack(y_lab, f_lab, f_all, alpha):
    """Regression estimator with delete-one jackknife variance (accounts for the fitted slope)."""
    n = len(y_lab); M = len(f_all); fbar = f_all.mean()
    def est(y, f):
        vf = f.var(ddof=1)
        L = 0.0 if vf <= 0 else np.cov(y, f, ddof=1)[0, 1] / vf
        return y.mean() + L * (fbar - f.mean()), L
    theta, L = est(y_lab, f_lab)
    Sy, Sf, Syf, Sff = y_lab.sum(), f_lab.sum(), (y_lab * f_lab).sum(), (f_lab ** 2).sum()
    m = n - 1
    sy, sf = Sy - y_lab, Sf - f_lab
    cov = (Syf - y_lab * f_lab) - sy * sf / m
    var = (Sff - f_lab ** 2) - sf ** 2 / m
    Li = np.where(var > 0, cov / np.where(var > 0, var, 1), 0.0)
    th_i = sy / m + Li * (fbar - sf / m)
    vJ = max(1 - n / M, 0) * (n - 1) / n * ((th_i - th_i.mean()) ** 2).sum()
    t = stats.t.ppf(1 - alpha / 2, n - 2)
    return theta, theta - t * np.sqrt(vJ), theta + t * np.sqrt(vJ), L

def batch_mean_cis(y, f, idx, alpha):
    """Vectorised over B draws of n labelled images from a finite population of M images."""
    M = len(y); B_, n = idx.shape
    Y = y[idx]; Fm = f[idx]; fbar = f.mean(); fpc = max(1 - n / M, 0)
    t1 = stats.t.ppf(1 - alpha / 2, n - 1); t2 = stats.t.ppf(1 - alpha / 2, n - 2)
    m = Y.mean(1); hw_c = t1 * np.sqrt(fpc * Y.var(1, ddof=1) / n)
    E = Y - Fm; est_d = E.mean(1) + fbar; hw_d = t1 * np.sqrt(fpc * E.var(1, ddof=1) / n)
    Sy, Sf = Y.sum(1, keepdims=True), Fm.sum(1, keepdims=True)
    Syf, Sff = (Y * Fm).sum(1, keepdims=True), (Fm ** 2).sum(1, keepdims=True)
    cf = Syf - Sy * Sf / n; vf = Sff - Sf ** 2 / n
    L = np.where(vf > 1e-12, cf / np.where(vf > 1e-12, vf, 1), 0.0)
    theta = (Sy / n + L * (fbar - Sf / n)).ravel()
    mm = n - 1; sy = Sy - Y; sf = Sf - Fm
    cv = (Syf - Y * Fm) - sy * sf / mm; vr = (Sff - Fm ** 2) - sf ** 2 / mm
    Li = np.where(vr > 1e-12, cv / np.where(vr > 1e-12, vr, 1), 0.0)
    th_i = sy / mm + Li * (fbar - sf / mm)
    hw_r = t2 * np.sqrt(fpc * (n - 1) / n * ((th_i - th_i.mean(1, keepdims=True)) ** 2).sum(1))
    return (m, hw_c), (est_d, hw_d), (theta, hw_r), L.ravel()

# ---------- harness: same loops and random streams as the pilot ----------
def prepare(df):
    df = df[df.is_scene_primary].reset_index(drop=True)
    for c in ("source_subset", "calibration_group"):
        df[c] = df[c].fillna("none")
    df["stratum"] = df.dataset + " | " + df.scientific_name + " | " + df.source_subset + " | " + df.calibration_group
    return df

def run_per_image(df, cal_df, models, pred, alpha, NS, B, seed, methods, test_cap=150, min_test=10, min_M=20):
    """Per unit and detector: coverage of validation-calibrated intervals (n=0) and of intervals recalibrated on n target images."""
    rng = np.random.default_rng(seed)
    sizes = df[df.model == models[0]].groupby(["dataset", "stratum"]).size().rename("M").reset_index()
    strata = sizes[sizes.M >= min_M].reset_index(drop=True)
    by = {(m, s): g for (m, s), g in df[df.stratum.isin(strata.stratum)].groupby(["model", "stratum"])}
    cal_od = {m: cal_df[(cal_df.model == m) & (cal_df.dataset == "OD-Valid")] for m in models}
    rows = []
    for _, st in strata.iterrows():
        for m in models:
            g = by[(m, st.stratum)]; p = g[pred].to_numpy(float); y = g.gt_count.to_numpy(float); M = len(y)
            if st.dataset != "OD-Valid":
                c = cal_od[m]; lo, hi = cp_split(c[pred].to_numpy(float), c.gt_count.to_numpy(float), p, alpha, "sqrt")
                rows.append(dict(dataset=st.dataset, stratum=st.stratum, model=m, M=M, n=0, method="OD-Valid calibration",
                                 coverage=np.mean((y >= lo) & (y <= hi)), cov_sd=np.nan, rel_width=np.mean(hi - lo) / y.mean(), frac_inf=0.0))
            for n in NS:
                if M - n < min_test: continue
                acc = {k: [[], [], 0] for k in methods}
                for _ in range(B):
                    perm = rng.permutation(M); ci, ti = perm[:n], perm[n:n + test_cap]
                    for k, fn in methods.items():
                        lo, hi = fn(p[ci], y[ci], p[ti], alpha, "sqrt")
                        acc[k][0].append(np.mean((y[ti] >= lo) & (y[ti] <= hi)))
                        w = hi - lo
                        if np.isfinite(w).all(): acc[k][1].append(np.mean(w) / y.mean())
                        else: acc[k][2] += 1
                for k in methods:
                    rows.append(dict(dataset=st.dataset, stratum=st.stratum, model=m, M=M, n=n, method=k, coverage=np.mean(acc[k][0]), cov_sd=np.std(acc[k][0]),
                                     rel_width=np.mean(acc[k][1]) if acc[k][1] else np.inf, frac_inf=acc[k][2] / B))
    return pd.DataFrame(rows)

def run_means(df, models, pred, alpha, NS, B, seed, min_M=20):
    """Per unit and detector: coverage and half-width of mean-density intervals from n hand-counted images."""
    rng = np.random.default_rng(seed)
    dd = df[df.has_density].copy()
    dd["pred_density"] = dd[pred] / dd.image_area_mm2
    sz = dd[dd.model == models[0]].groupby(["dataset", "stratum"]).size().rename("M").reset_index()
    st3 = sz[sz.M >= min_M].reset_index(drop=True)
    rows = []
    for _, st in st3.iterrows():
        for mdl in models:
            g = dd[(dd.model == mdl) & (dd.stratum == st.stratum)]
            y = g.gt_density_per_mm2.to_numpy(float); f = g.pred_density.to_numpy(float); M = len(y); truth = y.mean()
            r = np.corrcoef(y, f)[0, 1] if f.std() > 0 and y.std() > 0 else 0.0
            r2 = 1 - ((y - f) ** 2).sum() / ((y - truth) ** 2).sum()
            for n in NS:
                if n > 0.5 * M: continue
                idx = np.argsort(rng.random((B, M)), axis=1)[:, :n]
                (c, hc), (d, hd), (rg, hr), L = batch_mean_cis(y, f, idx, alpha)
                use_r = hr < hc; ad = np.where(use_r, rg, c); had = np.where(use_r, hr, hc)
                rows.append(dict(dataset=st.dataset, stratum=st.stratum, ood_level=g.ood_level.iloc[0], model=mdl, M=M, n=n, truth=truth, pearson_r=r, r2_paper=r2,
                                 naive_bias_pct=100 * (f.mean() - truth) / truth,
                                 cov_classical=np.mean(np.abs(c - truth) <= hc), cov_difference=np.mean(np.abs(d - truth) <= hd),
                                 cov_regression=np.mean(np.abs(rg - truth) <= hr), cov_adaptive=np.mean(np.abs(ad - truth) <= had),
                                 relhw_classical=hc.mean() / truth, ratio_difference=hd.mean() / hc.mean(), ratio_regression=hr.mean() / hc.mean(),
                                 ratio_adaptive=had.mean() / hc.mean(), frac_use_detector=use_r.mean(), lam_median=np.median(L)))
    return pd.DataFrame(rows)
