# -*- coding: utf-8 -*-
"""
Figure 6: Targeted Blood & Metabolic Biomarker Volcano Plots (Vpos & Vneg)
136 numeric Category 717 markers x 2 exposures = 272 tests; FWE Bonferroni threshold P < 1.84e-4.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.2,
    "axes.titlesize": 8.2,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "legend.fontsize": 6.0,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_POS = "#b2182b"
C_POS_LT = "#f4a582"
C_NEG = "#2166ac"
C_NEG_LT = "#92c5de"
OUT_DIR = "01_Submission/Figures/Main"
os.makedirs(OUT_DIR, exist_ok=True)

NAME_MAP = {
    "RBC": "Red blood cell count",
    "HCT": "Haematocrit",
    "Hb_orHGB_": "Haemoglobin",
    "uNa": "Urinary sodium",
    "TP": "Total protein",
    "Glu": "Glucose",
    "Phos": "Phosphate",
    "ALB": "Albumin",
    "NEUT#": "Neutrophil count",
    "NEUT%": "Neutrophil %",
    "ApoA": "Apolipoprotein A",
    "MCV": "MCV",
    "TG": "Triglycerides",
}

bio = pd.read_csv("02_Data_and_Results/results_20261215/biomarker/biomarker_results_fdr.csv")
fwe_p = 0.05 / 272.0          # 1.838e-4
fwe_nlp = -np.log10(fwe_p)    # 3.736

fig = plt.figure(figsize=(7.4, 3.6))
gs = gridspec.GridSpec(1, 2, wspace=0.26)

specs = [
    ("Pos", "a", r"$\mathbf{V_{pos}}$ (age-increasing)", C_POS, C_POS_LT, [
        ("RBC",       "Red blood cell count", (-0.015,  7.45)),
        ("uNa",       "Urinary sodium",       (-0.004,  5.65)),
        ("HCT",       "Haematocrit",          (-0.015,  5.00)),
        ("Hb_orHGB_", "Haemoglobin",          (-0.021,  3.15)),
        ("ALB",       "Albumin",              ( 0.012,  4.50)),
        ("MCV",       "MCV",                  ( 0.026,  3.15)),
        ("ApoA",      "ApoA",                 (-0.032,  2.30)),
    ]),
    ("Neg", "b", r"$\mathbf{V_{neg}}$ (age-decreasing)", C_NEG, C_NEG_LT, [
        ("TP",        "Total protein",        (-0.014,  6.55)),
        ("RBC",       "Red blood cell count", (-0.012,  5.35)),
        ("Glu",       "Glucose",              (-0.011,  4.65)),
        ("Phos",      "Phosphate",            ( 0.023,  4.85)),
        ("NEUT#",     "Neutrophil count",     (-0.004,  3.10)),
        ("ApoA",      "ApoA",                 (-0.034,  3.25)),
        ("uNa",       "Urinary sodium",       (-0.032,  2.40)),
    ]),
]

for idx, (yn, letter, title, col_main, col_lt, annots) in enumerate(specs):
    ax = fig.add_subplot(gs[idx])
    sub = bio[bio["yname"] == yn].copy()
    sub["neglogp"] = -np.log10(sub["p"].clip(lower=1e-20))

    is_fwe = sub["p"] < fwe_p
    is_fdr = (sub["q"] < 0.05) & ~is_fwe
    is_bg = ~(is_fwe | is_fdr)

    ax.scatter(sub.loc[is_bg, "std_beta"], sub.loc[is_bg, "neglogp"], s=11, color="#cccccc", alpha=0.70, edgecolors="none", label="n.s.")
    ax.scatter(sub.loc[is_fdr, "std_beta"], sub.loc[is_fdr, "neglogp"], s=20, color=col_lt, alpha=0.92, edgecolors="#666666", lw=0.35, label="FDR q < 0.05 only")
    ax.scatter(sub.loc[is_fwe, "std_beta"], sub.loc[is_fwe, "neglogp"], s=36, color=col_main, edgecolors="white", lw=0.5, zorder=5, label=f"FWE Bonf. (n={int(is_fwe.sum())})")

    ax.axhline(fwe_nlp, color=col_main, lw=0.8, ls="--", zorder=2)
    ax.axvline(0, color="#666666", lw=0.65, ls=":", zorder=1)
    if idx == 0:
        ax.text(0.0435, fwe_nlp - 0.14, r"FWE ($P = 1.84 \times 10^{-4}$)", ha="right", va="top", fontsize=5.5, color=col_main)
    else:
        ax.text(0.0435, fwe_nlp - 0.14, r"FWE ($P = 1.84 \times 10^{-4}$)", ha="right", va="top", fontsize=5.5, color=col_main)

    for xk, lbl, (tx, ty) in annots:
        hit = sub[sub["xname"] == xk]
        if len(hit):
            r = hit.iloc[0]
            sig = r["p"] < fwe_p
            ax.annotate(lbl, xy=(r["std_beta"], r["neglogp"]), xytext=(tx, ty),
                        ha="center", va="center",
                        fontsize=5.8 if sig else 5.2,
                        fontweight="bold" if sig else "normal",
                        color=col_main if sig else "#444444",
                        arrowprops=dict(arrowstyle="-", lw=0.48, color=col_main if sig else "#777777", alpha=0.85, shrinkA=1, shrinkB=2.5))

    ax.set_xlim(-0.045, 0.045)
    ax.set_ylim(-0.15, 8.35)
    ax.set_xlabel(r"Standardized association ($\beta$ per s.d.)")
    if idx == 0:
        ax.set_ylabel(r"$-\log_{10}(P)$")
    ax.set_title(title, pad=6)
    ax.legend(loc="upper right", fontsize=5.5, handletextpad=0.3, frameon=True, facecolor="white", edgecolor="none", framealpha=0.88)
    ax.text(-0.14 if idx == 0 else -0.10, 1.04, letter, transform=ax.transAxes, fontsize=11.0, fontweight="bold", ha="left", va="bottom")

for ext in ("pdf", "svg"):
    fig.savefig(os.path.join(OUT_DIR, f"Fig6_Biomarkers.{ext}"), bbox_inches="tight", pad_inches=0.07)
fig.savefig(os.path.join(OUT_DIR, "Fig6_Biomarkers.png"), dpi=300, bbox_inches="tight", pad_inches=0.07)
plt.close(fig)
print("Exported 01_Submission/Figures/Main/Fig6_Biomarkers.{pdf,svg,png}")
