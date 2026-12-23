# Formulae

What `sbuq.py` computes, written out. Function names are in square brackets. This file restates the frozen protocol (`PROTOCOL_v1.md`) and changes nothing in it.

## Notation

A unit is one species in one acquisition setting (dataset, species, source subset, calibration group), scene-primary images only, with at least 20 images. For image i of a unit:

    y_i    hand count                                  (gt_count)
    p_i    detector count at the chosen threshold      (model_specific; fixed_0p25 in the sensitivity run)
    a_i    image area in mm^2                          (image_area_mm2)
    Y_i    hand density per mm^2                       (gt_density_per_mm2)
    F_i    detector density = p_i / a_i
    M      number of images in the unit
    alpha  0.10 for 90% intervals (0.05 in the sensitivity run)
    s(p)   sqrt(p + 1), the scale given to a count's error

`model_specific` is the count at each detector's validation-selected threshold, as released in StomataBench's per-image table.

## 1. Per-image count intervals

### Conformal quantile [conformal_q]

Given scores e_1 .. e_n:

    k = ceil((n + 1)(1 - alpha))
    q = k-th smallest score      if k <= n
    q = +infinity                otherwise

At alpha = 0.10, q is finite from n = 9.

### Split conformal [cp_split]

Calibration images j = 1 .. n with detector count p_j and hand count y_j:

    e_j = |y_j - p_j| / s(p_j)
    q   = conformal quantile of e_1 .. e_n

Interval for a new image with detector count p:

    [ max(p - q s(p), 0),   p + q s(p) ]

It contains the hand count with probability at least 1 - alpha when the calibration images and the new image are exchangeable, for example drawn at random from the same species and setting.

It is used in two ways:

- OD-Valid calibration (rows with n = 0): the calibration images are the detector's OD-Valid images, and the interval is applied unchanged to every image of the target unit.
- Target recalibration: the calibration images are n = 10, 20 or 50 images drawn at random from the target unit.

### Jackknife+ around a ratio recalibration [cp_jackknife_ratio]

For each calibration image j, a slope fitted without it, and its residual:

    b_j = sum_{l != j} y_l / sum_{l != j} p_l          (denominator floored at 1e-9)
    R_j = |y_j - b_j p_j| / s(p_j)

For a new image with detector count p:

    k_lo  = floor(alpha (n + 1))
    k_hi  = ceil((1 - alpha)(n + 1))
    lower = k_lo-th smallest of { b_j p - R_j s(p) : j = 1 .. n }
    upper = k_hi-th smallest of { b_j p + R_j s(p) : j = 1 .. n }
    interval = [ max(lower, 0), upper ]

If k_hi > n or k_lo < 1 the interval is [0, +infinity). The formal guarantee is 1 - 2 alpha (Barber et al. 2021); observed coverage is close to 1 - alpha.

### Signed two-sided conformal [cp_signed], pilot only

    r_j  = (y_j - p_j) / s(p_j)
    q_hi = conformal quantile of r_1 .. r_n,   with alpha/2 in place of alpha
    q_lo = -(conformal quantile of -r_1 .. -r_n, with alpha/2 in place of alpha)
    interval = [ max(p + q_lo s(p), 0),   p + q_hi s(p) ]

Finite only from n = 2/alpha - 1, which is 19 at alpha = 0.10.

### How coverage and width are measured [run_per_image]

For each unit, detector and n: permute the unit's M images at random; the first n calibrate and up to the next 150 are test images. Repeat 50 times (seed 12). A unit needs at least 10 test images.

    coverage  = mean over draws of the share of test images with lower <= y <= upper
    rel_width = mean over draws of mean(upper - lower), divided by the unit's mean hand count

For OD-Valid calibration there is no draw: coverage is the share over all M images of the unit.

## 2. Species-mean density intervals

The M images of a unit are treated as a finite population. The target is the mean hand density over all of them:

    theta = (1/M) sum_i Y_i

n images are hand counted, chosen by simple random sampling without replacement. The detector runs on all M images.

    fpc     = max(1 - n/M, 0)                finite-population correction
    ybar    = mean of Y over the n hand-counted images
    fbar_n  = mean of F over the n hand-counted images
    Fbar    = mean of F over all M images
    s_y^2, s_f^2, s_yf = sample variances and covariance over the n images (divisor n - 1)
    t(c; v) = quantile c of Student's t with v degrees of freedom

### Hand counts alone [mean_classical]

    ybar  +/-  t(1 - alpha/2; n - 1) sqrt( fpc s_y^2 / n )

### Difference estimator [batch_mean_cis], comparison only

    d_i     = Y_i - F_i
    theta_D = Fbar + dbar
    theta_D  +/-  t(1 - alpha/2; n - 1) sqrt( fpc s_d^2 / n )

### Regression estimator, the primary method [mean_pp_jack, batch_mean_cis]

    lambda  = s_yf / s_f^2                   (0 if s_f^2 = 0)
    theta_R = ybar + lambda (Fbar - fbar_n)

Variance by delete-one jackknife, refitting the slope each time:

    theta_(-i) = theta_R recomputed without hand-counted image i   (Fbar unchanged)
    v_J        = fpc (n - 1)/n  sum_i ( theta_(-i) - mean_i theta_(-i) )^2

    theta_R  +/-  t(1 - alpha/2; n - 2) sqrt(v_J)

The detector's own bias cancels: if the detector over- or under-counts, lambda and the hand-counted images correct for it. The detector only has to move with the hand counts.

This is the textbook regression estimator (Cochran 1977). It has the same form as the PPI++ estimator for a mean as written in Li et al. 2026, Algorithm 1: their coefficient is N/(n + N) times the slope, and Fbar - fbar_n equals N/(n + N) times the gap between the unlabelled and labelled means. The one difference is that they estimate the detector's variance from all images and this code from the hand-counted ones. The difference estimator above is the original prediction-powered estimator (Angelopoulos et al. 2023, Algorithm S1) with lambda fixed at 1.

### How coverage and gain are measured [run_means]

Images with a physical scale only (`has_density`). For each unit, detector and n in {10, 20, 50} with n <= M/2: 400 random draws of n images (seed 13).

    coverage         = share of draws with |estimate - theta| <= half-width
    half-width ratio = mean half-width of the regression interval / mean half-width of hand counts alone, same draws

A ratio of 0.63 means intervals 37% narrower. The hand counts needed for equal precision scale roughly with the square of the ratio.

Also reported per unit and detector, over all M images:

    pearson_r      = Pearson correlation of Y and F
    r2_paper       = 1 - sum_i (Y_i - F_i)^2 / sum_i (Y_i - theta)^2
    naive_bias_pct = 100 (Fbar - theta) / theta      error of using detector densities with no hand counts

The "adaptive" columns take whichever interval is narrower in each draw. That rule lost coverage at small n in the pilot and is not recommended.

### Gain law (criterion C5)

    half-width ratio  ~  c sqrt(1 - pearson_r^2)

On the locked units at n = 20 the ratio sits a median 6% above sqrt(1 - r^2), with Spearman correlation 0.978.

The law itself is not new. For the mean of the M images at hand it is the large-sample variance of the regression estimator (Cochran 1977). Li et al. 2026, equation 3, give the version for the mean of a wider population, where the variance ratio is 1 - R^2 N/(n + N). What is tested here is how well it holds with 10 to 50 hand counts.

## 3. Split and pass criteria

Taxa of T-MSWP and T-GSH are ordered by SHA-256 of `stomata-uq-split-v1|dataset|taxon`. The first ceil(k/3) of a dataset's k taxa are development and the rest are locked [make_split in `reproduce.py`].

A cell is one unit and one detector. On locked units [criteria in `reproduce.py`]:

    C1  For each dataset and detector, coverage of OD-Valid-calibrated intervals pooled over all images of
        the locked units. Take the median over the 15 detectors. Pass: below 0.85 in T-MSWP and in T-GSH.
    C2  Mean coverage over cells, split conformal at n = 10 and jackknife+ at n = 20. Pass: 0.88 to 0.93.
    C3  Mean coverage of the regression interval over cells at n = 10 and n = 20. Pass: 0.87 to 0.93,
        and no dataset below 0.87.
    C4  Median over locked T-MSWP units of the half-width ratio at n = 20, for GDINO-SB and for SAM3-OD.
        Pass: at most 0.85.
    C5  Spearman correlation over all locked cells at n = 20 between the half-width ratio and
        sqrt(1 - pearson_r^2). Pass: at least 0.9.

## References

- Vovk V, Gammerman A, Shafer G. Algorithmic Learning in a Random World. Springer, 2005. (split conformal prediction)
- Barber RF, Candès EJ, Ramdas A, Tibshirani RJ. Predictive inference with the jackknife+. Annals of Statistics 49(1), 2021. https://doi.org/10.1214/20-AOS1965
- Cochran WG. Sampling Techniques, 3rd edition. Wiley, 1977. (regression estimator, finite-population correction)
- Angelopoulos AN, Bates S, Fannjiang C, Jordan MI, Zrnic T. Prediction-powered inference. Science 382, 2023. https://doi.org/10.1126/science.adi6000
- Angelopoulos AN, Duchi JC, Zrnic T. PPI++: Efficient prediction-powered inference. arXiv:2311.01453, 2023. https://arxiv.org/abs/2311.01453
- Li HH, Irgau M, Janmohamed N, Rieckmann KS, Lobell DB. Scalable vision-guided crop yield estimation. AAAI-26, 2026. https://doi.org/10.1609/aaai.v40i1.37026 (the same estimator family for zone-average crop yield)
