# -*- coding: utf-8 -*-
"""
Generate publication-grade Supplementary Figures S1-S5 in 01_Submission/Figures/Supplementary/:
  FigS1_Parcellation_Robustness.{pdf,png}: Glasser 360 vs Schaefer 100/200/400 (3x3)
  FigS2_GSR_Sensitivity.{pdf,png}: Global signal regression boundary condition (2x2)
  FigS3_Specification_Checks.{pdf,png}: Split-half, SES (+Edu/TDI), and quadratic age^2 checks (1x3)
  FigS4_GWAS_QQ.{pdf,png}: GWAS QQ plots for Vpos (lambda_GC=1.025) and Vneg (lambda_GC=1.024) (1x2)
  FigS5_Yeo7_Trajectories.{pdf,png}: Overall and sex-stratified Yeo-7 network age trajectories (1x2)
"""
import os
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 7.0,
    "axes.titlesize": 7.8,
    "axes.labelsize": 7.0,
    "xtick.labelsize": 6.0,
    "ytick.labelsize": 6.0,
    "legend.fontsize": 5.8,
    "axes.linewidth": 0.72,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_POS = "#b2182b"
C_NEG = "#2166ac"
SENS_DIR = "02_Data_and_Results/results_20261215/sensitivity"
OUT_DIR = "01_Submission/Figures/Supplementary"
os.makedirs(OUT_DIR, exist_ok=True)

def tight_crop(im, box, pad=4):
    sub = im.crop(box)
    a = np.array(sub)
    mask = (a < 248).any(axis=2)
    ys, xs = np.where(mask)
    if len(ys):
        sub = sub.crop((
            max(0, int(xs.min()) - pad),
            max(0, int(ys.min()) - pad),
            min(sub.width, int(xs.max()) + pad),
            min(sub.height, int(ys.max()) + pad),
        ))
    return sub

def draw_4x4_heatmap(ax, df4, title):
    mat = df4.iloc[:, 1:].values.astype(float)
    labels = list(df4.iloc[:, 0].values)
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="equal")
    ax.set_xticks(range(4))
    ax.set_yticks(range(4))
    ax.set_xticklabels(labels, rotation=32, ha="right", fontsize=5.6)
    ax.set_yticklabels(labels, fontsize=5.6)
    for i in range(4):
        for j in range(4):
            v = mat[i, j]
            if np.isnan(v):
                ax.text(j, i, "n/a", ha="center", va="center", fontsize=5.5, color="#666666")
            else:
                tc = "white" if abs(v) > 0.55 else "#111111"
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.6, color=tc, fontweight="bold" if i == j else "normal")
    ax.set_title(title, fontweight="bold", pad=4)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.5)
        sp.set_color("#aaaaaa")
    return im

# =============================================================================
# FIGURE S1: Parcellation Robustness (Glasser 360 vs Schaefer 100 / 200 / 400)
# =============================================================================
def build_fig_s1():
    summ = pd.read_csv(os.path.join(SENS_DIR, "sens_parc_summary.csv")).set_index("parcellation")
    fig = plt.figure(figsize=(8.6, 7.6))
    gs = gridspec.GridSpec(3, 3, hspace=0.46, wspace=0.38, width_ratios=[1.12, 1.05, 0.92])

    for r_idx, k in enumerate([100, 200, 400]):
        s = summ.loc[k]
        # Col 0: vertex-level group-mean scatter (crop off legacy MATLAB \n title at top 11%)
        ax0 = fig.add_subplot(gs[r_idx, 0])
        im_m = Image.open(os.path.join(SENS_DIR, f"sens_parc_{k}_mean_similarity.png")).convert("RGB")
        mw, mh = im_m.size
        im_m = tight_crop(im_m, (0, int(mh * 0.115), mw, mh), pad=4)
        ax0.imshow(im_m, interpolation="lanczos")
        ax0.axis("off")
        ax0.set_title(f"Schaefer {k}: group-mean (r = {s['r_mean_vertex']:.2f})", fontweight="bold", pad=3)
        if r_idx == 0:
            ax0.text(-0.10, 1.08, "a", transform=ax0.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

        # Col 1: within-participant Spearman rho distribution (pure vector)
        ax1 = fig.add_subplot(gs[r_idx, 1])
        sub = pd.read_csv(os.path.join(SENS_DIR, f"sens_parc_{k}_subject_similarity.csv"))
        rhos = sub["rho"].dropna().values
        ax1.hist(rhos, bins=55, color=C_NEG, alpha=0.72, edgecolor="white", lw=0.25)
        med = float(np.median(rhos))
        ax1.axvline(med, color=C_POS, lw=1.1, ls="--")
        ax1.set_xlim(-0.15, 0.85)
        ax1.set_xlabel(r"Within-participant Spearman $\rho$")
        ax1.set_ylabel("Participants")
        ax1.set_title(f"Schaefer {k}: median $\\rho$ = {med:.2f} (5–95%: {s['rho_lo']:.2f}–{s['rho_hi']:.2f})", fontweight="bold", pad=4, fontsize=6.8)
        if r_idx == 0:
            ax1.text(-0.22, 1.08, "b", transform=ax1.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

        # Col 2: 4x4 Vpos/Vneg correlation heatmap (pure vector)
        ax2 = fig.add_subplot(gs[r_idx, 2])
        df4 = pd.read_csv(os.path.join(SENS_DIR, f"sens_parc_{k}_posneg_4x4.csv"))
        draw_4x4_heatmap(ax2, df4, f"Schaefer {k}: $V_{{pos}}$/$V_{{neg}}$ r")
        if r_idx == 0:
            ax2.text(-0.34, 1.08, "c", transform=ax2.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"FigS1_Parcellation_Robustness.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print("Exported FigS1_Parcellation_Robustness.{pdf,png}")

# =============================================================================
# FIGURE S2: Global Signal Regression (GSR) Boundary Condition
# NOTE: Main pipeline = WITHOUT GSR (193 Vpos, 75 Vneg, mean range 0.51-0.90);
#       GSR sensitivity = WITH GSR (global signal removed; 0 Vpos, 359 Vneg).
# =============================================================================
def build_fig_s2():
    fig = plt.figure(figsize=(8.2, 6.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.34)

    # Panel a: Group-mean variability with GSR (x, 0.47-0.66) vs without GSR / main (y, 0.51-0.90)
    # Crop off legacy MATLAB title & swapped axis labels, then add clean corrected axis labels
    ax_a = fig.add_subplot(gs[0, 0])
    im_gm = Image.open(os.path.join(SENS_DIR, "sens_gsr_mean_similarity.png")).convert("RGB")
    arr_gm = np.array(im_gm)
    gh, gw, _ = arr_gm.shape
    # Blank out swapped MATLAB x-label (bottom ~6.5%) and y-label (left ~6.8%) while keeping tick numbers intact
    arr_gm[int(gh * 0.935):, :, :] = 255
    arr_gm[:, :int(gw * 0.068), :] = 255
    im_gm_clean = tight_crop(Image.fromarray(arr_gm), (0, int(gh * 0.115), gw, gh), pad=4)
    ax_a.imshow(im_gm_clean, interpolation="lanczos")
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    ax_a.set_xlabel("Mean variability (with GSR)", labelpad=4)
    ax_a.set_ylabel("Mean variability (without GSR, main)", labelpad=4)
    ax_a.set_title("Group-mean variability (r = −0.58)", fontweight="bold", pad=5)
    ax_a.text(-0.14, 1.06, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # Panel b: Within-participant Spearman rho distribution
    ax_b = fig.add_subplot(gs[0, 1])
    sub = pd.read_csv(os.path.join(SENS_DIR, "sens_gsr_subject_similarity.csv"))
    rhos = sub["rho"].dropna().values
    med = float(np.median(rhos))
    p5, p95 = np.percentile(rhos, [5, 95])
    ax_b.hist(rhos, bins=60, color="#5d6d7e", alpha=0.78, edgecolor="white", lw=0.25)
    ax_b.axvline(0, color="#222222", lw=0.75, ls=":")
    ax_b.axvline(med, color=C_POS, lw=1.2, ls="--", label=f"Median = {med:.2f}")
    ax_b.set_xlim(-0.75, 0.45)
    ax_b.set_xlabel(r"Within-participant Spearman $\rho$ (with GSR vs main)")
    ax_b.set_ylabel("Participants")
    ax_b.set_title(f"Individual spatial agreement (5–95%: {p5:.2f} to {p95:.2f})", fontweight="bold", pad=5)
    ax_b.legend(loc="upper right", fontsize=6.0)
    ax_b.text(-0.18, 1.06, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # Panel c: 360-region age-effect t-map inversion (with GSR vs without GSR / main)
    # Note: *_nogs.csv is global-signal-removed (WITH GSR, 0 Vpos / 359 Vneg);
    #       *_gsr.csv is main pipeline (WITHOUT GSR, 193 Vpos / 75 Vneg).
    ax_c = fig.add_subplot(gs[1, 0])
    df_with_gsr = pd.read_csv(os.path.join(SENS_DIR, "sens_gsr_age_effect_nogs.csv"))
    df_main_nogsr = pd.read_csv(os.path.join(SENS_DIR, "sens_gsr_age_effect_gsr.csv"))
    m = df_with_gsr[["yname", "t", "p_bonf"]].merge(df_main_nogsr[["yname", "t", "p_bonf"]], on="yname", suffixes=("_withgsr", "_main"))
    r_inv = float(np.corrcoef(m["t_withgsr"], m["t_main"])[0, 1])
    col_pts = np.where((m["p_bonf_main"] < 0.05) & (m["t_main"] > 0), C_POS,
              np.where((m["p_bonf_main"] < 0.05) & (m["t_main"] < 0), C_NEG, "#999999"))
    ax_c.axhline(0, color="#aaaaaa", lw=0.6, ls=":")
    ax_c.axvline(0, color="#aaaaaa", lw=0.6, ls=":")
    ax_c.scatter(m["t_withgsr"], m["t_main"], s=14, c=col_pts, alpha=0.80, edgecolors="white", lw=0.25)
    ax_c.set_xlabel("Age effect t-statistic (with GSR)")
    ax_c.set_ylabel("Age effect t-statistic (without GSR, main)")
    ax_c.set_title(f"Age-effect gradient inversion (r = {r_inv:.2f})", fontweight="bold", pad=5)
    ax_c.text(-0.18, 1.06, "c", transform=ax_c.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # Panel d: 4x4 Pos/Neg correlation matrix (corrected GSR vs no-GSR labels!)
    ax_d = fig.add_subplot(gs[1, 1])
    df4 = pd.read_csv(os.path.join(SENS_DIR, "sens_gsr_posneg_4x4.csv"))
    # Fix inverted legacy labels: rows/cols 0-1 are WITH GSR (0 Vpos -> NaN), rows/cols 2-3 are WITHOUT GSR (main)
    df4.iloc[:, 0] = ["Vpos (GSR)", "Vneg (GSR)", "Vpos (no-GSR)", "Vneg (no-GSR)"]
    draw_4x4_heatmap(ax_d, df4, r"Cross-pipeline $V_{\mathrm{pos}}$/$V_{\mathrm{neg}}$ correlations")
    ax_d.text(-0.26, 1.06, "d", transform=ax_d.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"FigS2_GSR_Sensitivity.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print("Exported FigS2_GSR_Sensitivity.{pdf,png}")

# =============================================================================
# FIGURE S3: Specification Checks of the 360-Region Age Map (1x3)
# =============================================================================
def build_fig_s3():
    fig = plt.figure(figsize=(8.6, 3.05))
    gs = gridspec.GridSpec(1, 3, wspace=0.34, width_ratios=[1.05, 1.0, 1.0])

    # Panel a: Split-half reproducibility (cropped cleanly from sens_spec_figure.png)
    ax_a = fig.add_subplot(gs[0])
    im_sp = Image.open(os.path.join(SENS_DIR, "sens_spec_figure.png")).convert("RGB")
    w, h = im_sp.size
    crop_a = tight_crop(im_sp, (int(w * 0.06), int(h * 0.215), int(w * 0.36), int(h * 0.99)), pad=4)
    ax_a.imshow(crop_a, interpolation="lanczos")
    ax_a.axis("off")
    ax_a.set_title("Split-half reproducibility (r = 0.984)", fontweight="bold", pad=5)
    ax_a.text(-0.08, 1.06, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # Panel b: Socioeconomic covariates (+Education & TDI, pure vector)
    ax_b = fig.add_subplot(gs[1])
    m_main = pd.read_csv(os.path.join(SENS_DIR, "sens_spec_main.csv"))
    m_ses = pd.read_csv(os.path.join(SENS_DIR, "sens_spec_education_tdi.csv"))
    mg = m_main[["yname", "t", "mask"]].merge(m_ses[["yname", "t"]], on="yname", suffixes=("_main", "_ses"))
    r_ses = float(np.corrcoef(mg["t_main"], mg["t_ses"])[0, 1])
    cols = np.where(mg["mask"] == 1, C_POS, np.where(mg["mask"] == -1, C_NEG, "#999999"))
    ax_b.plot([-25, 30], [-25, 30], color="#444444", lw=0.75, ls="--", zorder=1)
    ax_b.scatter(mg["t_main"], mg["t_ses"], s=13, c=cols, alpha=0.80, edgecolors="white", lw=0.25, zorder=2)
    ax_b.set_xlim(-22, 31)
    ax_b.set_ylim(-22, 31)
    ax_b.set_xlabel("Age t-statistic (main model)")
    ax_b.set_ylabel("Age t-statistic (+ education & TDI)")
    ax_b.set_title(f"SES covariate control (r = {r_ses:.3f})", fontweight="bold", pad=5)
    ax_b.text(-0.22, 1.06, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # Panel c: Quadratic age^2 term distribution (pure vector)
    ax_c = fig.add_subplot(gs[2])
    mq = pd.read_csv(os.path.join(SENS_DIR, "sens_spec_age_quadratic.csv"))
    n_sig = int((mq["p_bonf"] < 0.05).sum())
    t_bonf = 3.81  # two-sided Bonferroni for 360 parcels (df ~ 35,357)
    ax_c.hist(mq["t"], bins=32, color=C_NEG, alpha=0.68, edgecolor="white", lw=0.3)
    ax_c.axvline(0, color="#333333", lw=0.75)
    ax_c.axvline(t_bonf, color=C_POS, lw=0.85, ls="--")
    ax_c.axvline(-t_bonf, color=C_POS, lw=0.85, ls="--")
    ax_c.set_xlabel(r"Quadratic $\mathrm{age}^2$ term ($t$-statistic)")
    ax_c.set_ylabel("Glasser-360 parcels")
    ax_c.set_title(rf"Nonlinear $\mathrm{{age}}^2$ ({n_sig}/360 Bonf. sig.)", fontweight="bold", pad=5)
    ax_c.text(-0.22, 1.06, "c", transform=ax_c.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"FigS3_Specification_Checks.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print("Exported FigS3_Specification_Checks.{pdf,png}")

# =============================================================================
# FIGURE S4: GWAS QQ Plots (Vpos & Vneg)
# =============================================================================
def build_fig_s4():
    im = Image.open("02_Data_and_Results/results_20261215/figures/FigS_qq.png").convert("RGB")
    w, h = im.size
    left_im = tight_crop(im, (int(w * 0.04), 0, int(w * 0.505), h), pad=6)
    right_im = tight_crop(im, (int(w * 0.525), 0, int(w * 0.96), h), pad=6)

    fig = plt.figure(figsize=(7.6, 3.65))
    gs = gridspec.GridSpec(1, 2, wspace=0.14)
    for idx, (sub_im, ltr) in enumerate([(left_im, "a"), (right_im, "b")]):
        ax = fig.add_subplot(gs[idx])
        ax.imshow(sub_im, interpolation="lanczos")
        ax.axis("off")
        ax.text(-0.04, 1.02, ltr, transform=ax.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"FigS4_GWAS_QQ.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print("Exported FigS4_GWAS_QQ.{pdf,png}")

# =============================================================================
# FIGURE S5: Yeo-7 Functional Network Age Trajectories (Overall & Sex-Stratified)
# =============================================================================
def build_fig_s5():
    psd1 = Image.open("04_Design_Assets/Variability_Figs/Figure 2.psd").convert("RGB")
    psd2 = Image.open("04_Design_Assets/Variability_Figs/Variability-Fig 2.psd").convert("RGB")
    crop_all = tight_crop(psd1, (1705, 195, 2380, 790), pad=6)
    # Include full 0.85 tick on left while blanking out legacy "Yeo 7n" title above plot box
    sub2 = psd2.crop((1845, 156, 2479, 815))
    arr2 = np.array(sub2)
    arr2[:16, 110:, :] = 255  # erase bottom of legacy "Yeo 7n" title without touching 0.85 tick
    crop_sex = tight_crop(Image.fromarray(arr2), (0, 0, sub2.width, sub2.height), pad=6)

    fig = plt.figure(figsize=(7.6, 3.70))
    gs = gridspec.GridSpec(1, 2, wspace=0.18, width_ratios=[1.0, 1.05])
    ax_a = fig.add_subplot(gs[0])
    ax_a.imshow(crop_all, interpolation="lanczos")
    ax_a.axis("off")
    ax_a.set_title("Overall Yeo-7 trajectories (44–82 years)", fontweight="bold", pad=8)
    ax_a.text(-0.06, 1.06, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    ax_b = fig.add_subplot(gs[1])
    ax_b.imshow(crop_sex, interpolation="lanczos")
    ax_b.axis("off")
    ax_b.set_title("Sex-stratified Yeo-7 trajectories (M vs F)", fontweight="bold", pad=8)
    ax_b.text(-0.06, 1.06, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"FigS5_Yeo7_Trajectories.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print("Exported FigS5_Yeo7_Trajectories.{pdf,png}")

if __name__ == "__main__":
    build_fig_s1()
    build_fig_s2()
    build_fig_s3()
    build_fig_s4()
    build_fig_s5()
