#!/usr/bin/env python3
"""Draw the two overview figures from the committed result tables.

Usage:  python figures.py [results_folder]
Writes pilot_overview.png and confirmation_overview.png into that folder.
"""
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

RES = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).parent / "results")
GREY = "#6B6B6B"
COL = {"OD-Valid": GREY, "T-MAWP": "#0072B2", "T-DCWP": "#B35806", "T-MSWP": "#00805E", "T-GSH": "#AA4499"}
MRK = {"OD-Valid": "o", "T-MAWP": "s", "T-MSWP": "^", "T-GSH": "D"}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "axes.titlelocation": "left", "axes.titleweight": "regular",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})


def strip(ax, labels, values, colors, jitter=0.12, seed=0):
    """Jittered points with a bold median tick, one group per x position."""
    rng = np.random.default_rng(seed)
    for i, (v, c) in enumerate(zip(values, colors)):
        v = np.asarray(v, float)
        ax.scatter(i + rng.uniform(-jitter, jitter, len(v)), v, s=10, color=c, alpha=0.6, linewidths=0, zorder=2)
        ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="black", lw=1.6, zorder=3)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels)


def letter(ax, s, dx, dy):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")


def binom(name):
    a = name.split()[:2]
    return r"$\it{" + a[0] + r"\ " + a[1] + "}$"


def pilot():
    zs = pd.read_csv(RES / "pilot_zero_shot_coverage.csv")
    fs = pd.read_csv(RES / "pilot_few_shot_intervals.csv")
    pm = pd.read_csv(RES / "pilot_group_mean_intervals.csv")
    name = {"OD-Valid": "training species", "T-MAWP": "new species, same microscope", "T-MSWP": "other lab and annotators", "T-GSH": "multi-source monocots"}
    fig = plt.figure(figsize=(7.2, 5.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], width_ratios=[0.8, 1.2], hspace=0.68, wspace=0.42)
    ax_a, ax_b, ax_c = fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    za = zs[(zs.pred == "model_specific") & (zs.scale == "sqrt")]
    order = ["OD-Valid (held-out half)", "T-MAWP L1 (same microscope)", "T-MAWP L2 (same microscope)", "T-MAWP L3 (same microscope)", "T-MAWP L4 (same microscope)",
             "T-DCWP (new microscope)", "T-MSWP (other lab + annotators)", "T-GSH (multi-source, monocots)"]
    ticks = ["training species\n(held-out half)", "L1", "L2", "L3", "L4", "new\nmicroscope", "other\nlab", "multi-\nsource"]
    cols = [COL["OD-Valid"]] + [COL["T-MAWP"]] * 4 + [COL["T-DCWP"], COL["T-MSWP"], COL["T-GSH"]]
    strip(ax_a, ticks, [za[za.target == t].coverage for t in order], cols)
    ax_a.axhline(0.90, color=GREY, lw=0.8, ls="--", zorder=0)
    ax_a.text(7.45, 0.92, "nominal 90%", ha="right", va="bottom", fontsize=8, color=GREY)
    ax_a.set_ylim(-0.04, 1.08)
    ax_a.set_xlim(-0.6, 7.6)
    ax_a.set_ylabel("Coverage of 90%\ncount intervals")
    ax_a.set_xlabel("Images the intervals are applied to\n(L1 to L4: new species on the training microscope, same genus to new order)")
    ax_a.set_title("Intervals calibrated on validation images lose coverage on every new target")

    fb = fs[(fs.n == 20) & (fs.method == "jackknife+ ratio")]
    dsb = ["OD-Valid", "T-MAWP", "T-MSWP", "T-GSH"]
    bp = ax_b.boxplot([fb[fb.dataset == d].rel_width.to_numpy() for d in dsb], positions=range(4), widths=0.55, patch_artist=True, whis=(5, 95),
                      showfliers=False, medianprops=dict(color="black", lw=1.4))
    for patch, d in zip(bp["boxes"], dsb):
        patch.set_facecolor(COL[d])
        patch.set_alpha(0.55)
        patch.set_edgecolor(COL[d])
    ax_b.set_yscale("log")
    ax_b.set_ylim(0.12, 12)
    ax_b.set_yticks([0.25, 0.5, 1, 2, 4, 8])
    ax_b.set_yticklabels(["0.25", "0.5", "1", "2", "4", "8"])
    ax_b.minorticks_off()
    ax_b.set_xticks(range(4))
    ax_b.set_xticklabels(["training\nspecies", "new\nspecies", "other\nlab", "multi-\nsource"])
    ax_b.set_ylabel("Interval width / mean count")
    ax_b.set_title("After 20 target images coverage\nis 0.90; width is the cost")

    pc = pm[pm.n == 20]
    rr = np.linspace(pc.pearson_r.min() - 0.02, 0.975, 200)
    ax_c.plot(rr, np.sqrt(1 - rr ** 2), color="black", lw=0.9, zorder=1)
    ax_c.axhline(1.0, color=GREY, lw=0.8, ls="--", zorder=0)
    for d in dsb:
        g = pc[pc.dataset == d]
        ax_c.scatter(g.pearson_r, g.ratio_regression, s=12, marker=MRK[d], color=COL[d], alpha=0.75, linewidths=0, zorder=2)
    ax_c.set_xlim(pc.pearson_r.min() - 0.08, 1.05)
    ax_c.set_ylim(0.12, pc.ratio_regression.max() + 0.08)
    ax_c.set_xlabel("Correlation of detector and hand-counted density\nwithin a species")
    ax_c.set_ylabel("Interval half-width,\nrelative to hand counting alone")
    ax_c.text(1.04, 1.015, "no gain", fontsize=8, color=GREY, va="bottom", ha="right")
    ax_c.annotate(r"$\sqrt{1-r^2}$", xy=(-0.32, 0.947), xytext=(-0.32, 0.76), fontsize=8, ha="center", va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color="black"))
    ax_c.legend(handles=[Line2D([], [], marker=MRK[d], ls="", color=COL[d], markersize=4, label=name[d]) for d in dsb], loc="lower left", handletextpad=0.2, borderaxespad=0.3)
    ax_c.set_title("Gain for a species mean follows\nthe detector's correlation")
    letter(ax_a, "a", -0.075, 1.08)
    letter(ax_b, "b", -0.26, 1.1)
    letter(ax_c, "c", -0.2, 1.1)
    fig.savefig(RES / "pilot_overview.png")
    plt.close(fig)


def confirmation():
    cpi = pd.read_csv(RES / "confirm_per_image.csv")
    cm = pd.read_csv(RES / "confirm_species_means.csv")
    green, purple = COL["T-MSWP"], COL["T-GSH"]
    z = cpi[cpi.n == 0]
    zp = z.assign(w=z.coverage * z.M).groupby(["dataset", "model"]).agg(w=("w", "sum"), M=("M", "sum"))
    zp = (zp.w / zp.M).rename("coverage").reset_index()
    rc = cpi[(cpi.n == 20) & (cpi.method == "jackknife+ ratio")].groupby(["dataset", "model"]).coverage.mean().reset_index()
    g20 = cm[cm.n == 20].copy()
    g20["species"] = g20.stratum.str.split(" \\| ").str[1]
    ms = g20[g20.dataset == "T-MSWP"]
    det_order = ms.groupby("model").ratio_regression.median().sort_values(ascending=False).index.tolist()
    passing = ms.groupby("model").ratio_regression.median().loc[lambda s: s <= 0.85]
    lo, hi = g20.loc[g20.ratio_regression.idxmin()], g20.loc[g20.ratio_regression.idxmax()]
    wh = g20[g20.species == "Triticum aestivum"]

    fig = plt.figure(figsize=(7.2, 5.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.05], height_ratios=[0.9, 1.1], hspace=0.66, wspace=0.62)
    ax_a, ax_b, ax_c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])

    vals = [zp[zp.dataset == "T-MSWP"].coverage, rc[rc.dataset == "T-MSWP"].coverage, zp[zp.dataset == "T-GSH"].coverage, rc[rc.dataset == "T-GSH"].coverage]
    strip(ax_a, ["before", "after", "before ", "after "], vals, [green, green, purple, purple], jitter=0.13)
    ax_a.axhline(0.90, color=GREY, lw=0.8, ls="--", zorder=0)
    ax_a.set_ylim(-0.04, 1.12)
    ax_a.set_xlim(-0.6, 3.6)
    ax_a.set_ylabel("Coverage of 90%\ncount intervals")
    ax_a.set_xlabel("Before and after recalibrating\non 20 target images")
    ax_a.text(0.5, 1.04, "other lab", ha="center", va="bottom", fontsize=8, color=green)
    ax_a.text(2.5, 1.04, "multi-source", ha="center", va="bottom", fontsize=8, color=purple)
    ax_a.set_title("Recalibration restores coverage\non the locked species")

    rr = np.linspace(g20.pearson_r.min() - 0.02, 0.992, 300)
    ax_b.plot(rr, np.sqrt(1 - rr ** 2), color="black", lw=0.9, zorder=1)
    ax_b.axhline(1.0, color=GREY, lw=0.8, ls="--", zorder=0)
    for d, mk, col in (("T-MSWP", "^", green), ("T-GSH", "D", purple)):
        g = g20[g20.dataset == d]
        ax_b.scatter(g.pearson_r, g.ratio_regression, s=12, marker=mk, color=col, alpha=0.75, linewidths=0, zorder=2)
    ax_b.set_xlim(g20.pearson_r.min() - 0.1, 1.07)
    ax_b.set_ylim(0.03, g20.ratio_regression.max() + 0.14)
    ax_b.set_xlabel("Correlation of detector and hand-counted\ndensity within a species")
    ax_b.set_ylabel("Interval half-width, relative\nto hand counting alone")
    line = dict(arrowstyle="-", lw=0.6, color="black")
    ax_b.annotate("wheat,\n15 detectors", xy=(wh.pearson_r.median(), wh.ratio_regression.min() - 0.03), xytext=(wh.pearson_r.median() + 0.02, 0.78), fontsize=8, ha="center", va="top", arrowprops=line)
    ax_b.annotate(f"{lo.model} on\n{binom(lo.species)}", xy=(lo.pearson_r - 0.012, lo.ratio_regression + 0.005), xytext=(0.30, 0.24), fontsize=8, ha="center", va="center", arrowprops=line)
    ax_b.annotate(f"{hi.model} on {binom(hi.species)}", xy=(hi.pearson_r + 0.02, hi.ratio_regression), xytext=(0.12, hi.ratio_regression), fontsize=8, ha="left", va="center", arrowprops=line)
    ax_b.legend(handles=[Line2D([], [], marker="^", ls="", color=green, markersize=4, label="other lab"), Line2D([], [], marker="D", ls="", color=purple, markersize=4, label="multi-source")],
                loc="upper right", bbox_to_anchor=(1.02, 0.86), handletextpad=0.2, borderaxespad=0.3)
    ax_b.set_title("Gain follows the correlation law")

    rng = np.random.default_rng(5)
    for i, mdl in enumerate(det_order):
        v = ms[ms.model == mdl].ratio_regression.to_numpy()
        ax_c.scatter(v, i + rng.uniform(-0.16, 0.16, len(v)), s=10, color=green, alpha=0.6, linewidths=0, zorder=2)
        ax_c.plot([np.median(v)] * 2, [i - 0.33, i + 0.33], color="black", lw=1.6, zorder=3)
    ax_c.axvline(1.0, color=GREY, lw=0.8, ls="--", zorder=0)
    ax_c.axvline(0.85, color=GREY, lw=0.8, ls=":", zorder=0)
    ax_c.set_yticks(range(len(det_order)))
    ax_c.set_yticklabels(det_order)
    for lab in ax_c.get_yticklabels():
        if lab.get_text() in ("GDINO-SB", "SAM3-OD"):
            lab.set_fontweight("bold")
    ax_c.set_ylim(-0.6, len(det_order) + 0.25)
    ax_c.set_xlim(0.1, ms.ratio_regression.max() + 0.06)
    ax_c.set_xlabel("Interval half-width, relative to\nhand counting alone (20 hand counts)")
    ax_c.text(0.84, len(det_order) - 0.2, "criterion 0.85", fontsize=8, color=GREY, ha="right", va="center")
    ax_c.text(1.012, len(det_order) - 0.2, "no gain", fontsize=8, color=GREY, ha="left", va="center")
    ax_c.set_title(f"{len(passing)} of {ms.model.nunique()} detectors meet the 0.85\ncriterion across labs")
    letter(ax_a, "a", -0.3, 1.1)
    letter(ax_b, "b", -0.3, 1.06)
    letter(ax_c, "c", -0.42, 1.035)
    fig.savefig(RES / "confirmation_overview.png")
    plt.close(fig)


if __name__ == "__main__":
    pilot()
    confirmation()
    print("wrote", RES / "pilot_overview.png", "and", RES / "confirmation_overview.png")
