# -*- coding: utf-8 -*-
"""
Final balanced, high-resolution Figure 5:
  Top (full width, zero side margins): High-res cropped Genome-wide Manhattan (Panels a & b)
  Bottom-left (Panel c): Chr 2q14.1 LocusZoom + PAX8 / IGKV1OR2-108 gene track (pure vector)
  Bottom-right (Panel d): Olink plasma PWAS volcano across 1,459 proteins (pure vector)
"""
import os, subprocess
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
    "svg.fonttype": "none",
    "font.size": 7.2,
    "axes.titlesize": 8.0,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_POS = "#b2182b"
C_NEG = "#2166ac"
C_POS_LT = "#f4a582"
OUT_DIR = "01_Submission/Figures/Main"
os.makedirs(OUT_DIR, exist_ok=True)

# Render vector Fig5_manhattan.pdf at ultra-high resolution (4400 px wide) via macOS sips, fallback to 2880px PNG
pdf_src = "02_Data_and_Results/results_20261215/figures/Fig5_manhattan.pdf"
hi_png = "/Users/xinranwu/.gemini/antigravity/brain/b089179f-c216-41fe-ae40-3b5c19af4430/scratch/fig5_man_hires.png"
res = subprocess.run(["sips", "-s", "format", "png", "-Z", "4400", pdf_src, "--out", hi_png],
                     stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
img_path = hi_png if (res.returncode == 0 and os.path.exists(hi_png)) else "02_Data_and_Results/results_20261215/figures/Fig5_manhattan.png"

# Auto-crop whitespace around Manhattan plot tightly
im = Image.open(img_path).convert("RGB")
arr = np.asarray(im)
non_white = (arr < 248).any(axis=2)
ys, xs = np.where(non_white)
pad = 12
y0, y1 = max(0, ys.min() - pad), min(arr.shape[0], ys.max() + pad)
x0, x1 = max(0, xs.min() - pad), min(arr.shape[1], xs.max() + pad)
man_crop = arr[y0:y1, x0:x1]
aspect = man_crop.shape[1] / float(man_crop.shape[0])
print(f"Loaded Manhattan from {os.path.basename(img_path)}: cropped {man_crop.shape[1]}x{man_crop.shape[0]} (aspect={aspect:.3f})")

gw = pd.read_csv("02_Data_and_Results/results_20261215/gwas/gwas_hits.csv")
pwas = pd.read_csv("02_Data_and_Results/results_20261215/proteomics/SM_T8_PWAS.csv")

# Exact balanced geometry: full-width top Manhattan matching its native aspect ratio + clean bottom row
fig_w = 7.4
top_w = 6.95
top_h = top_w / aspect          # ~5.1-5.3 in, zero horizontal margins!
bot_h = 2.75
gap_h = 0.58
fig_h = top_h + gap_h + bot_h + 0.45

fig = plt.figure(figsize=(fig_w, fig_h))

# Place top Manhattan spanning full width [left=0.03, width=0.94]
top_bottom = (bot_h + gap_h + 0.25) / fig_h
top_height = top_h / fig_h
ax_top = fig.add_axes([0.03, top_bottom, 0.94, top_height])
ax_top.imshow(man_crop, interpolation="lanczos", aspect="equal")
ax_top.axis("off")

# Place bottom GridSpec aligned nicely with top Manhattan's inner axes
bot_bottom = 0.065
bot_top = (bot_h + 0.25) / fig_h
gs_bot = gridspec.GridSpec(1, 2, left=0.10, right=0.96, bottom=bot_bottom, top=bot_top,
                           width_ratios=[1.12, 1.0], wspace=0.34)

# Panel c: Chr 2q14.1 LocusZoom + gene track
gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_bot[0], height_ratios=[3.2, 1.0], hspace=0.06)
ax_c1 = fig.add_subplot(gs_c[0])
ax_c2 = fig.add_subplot(gs_c[1], sharex=ax_c1)

gw["pos_mb"] = gw["pos"] / 1e6
gw["neglogp"] = -np.log10(gw["p"])
lead = gw.loc[gw["p"].idxmin()]

ax_c1.scatter(gw["pos_mb"], gw["neglogp"], s=22, color=C_POS, alpha=0.84, edgecolors="white", lw=0.3, zorder=3)
ax_c1.scatter([lead["pos_mb"]], [lead["neglogp"]], s=52, marker="D", color="#67001f", edgecolors="white", lw=0.5, zorder=5)
ax_c1.axhline(-np.log10(5e-8), color="#444444", lw=0.75, ls="--")
ax_c1.text(113.98, -np.log10(5e-8) + 0.25, r"$P = 5 \times 10^{-8}$", fontsize=5.8, color="#444444")
ax_c1.annotate(r"$\mathbf{rs62158168}$" + "\n" + r"($P = 2.14 \times 10^{-11}$)",
               xy=(lead["pos_mb"], lead["neglogp"]),
               xytext=(lead["pos_mb"] - 0.088, lead["neglogp"] - 0.35),
               fontsize=5.9, color="#67001f",
               arrowprops=dict(arrowstyle="-", lw=0.55, color="#67001f"))
s2 = gw[gw["snp"] == "rs12616641"]
if len(s2):
    r2 = s2.iloc[0]
    ax_c1.annotate("rs12616641", xy=(r2["pos_mb"], r2["neglogp"]),
                   xytext=(r2["pos_mb"] + 0.032, r2["neglogp"] + 0.15),
                   fontsize=5.7, color="#333333",
                   arrowprops=dict(arrowstyle="-", lw=0.45, color="#666666"))

ax_c1.set_xlim(113.97, 114.19)
ax_c1.set_ylim(6.5, 11.9)
ax_c1.set_ylabel(r"$-\log_{10}(P)$")
ax_c1.set_title(r"Chr 2q14.1 regional locus for $V_{\mathrm{pos}}$ ($n = 19,130$)", fontweight="bold", pad=5)
plt.setp(ax_c1.get_xticklabels(), visible=False)
ax_c1.text(-0.18, 1.07, "c", transform=ax_c1.transAxes, fontsize=11.0, fontweight="bold", ha="left", va="bottom")

ax_c2.plot([113.973, 114.036], [0.55, 0.55], color=C_NEG, lw=3.4, solid_capstyle="butt")
ax_c2.text(114.004, 0.08, "PAX8", ha="center", va="bottom", fontsize=6.2, fontstyle="italic", fontweight="bold", color=C_NEG)
ax_c2.plot([114.160, 114.168], [0.55, 0.55], color="#555555", lw=3.4, solid_capstyle="butt")
ax_c2.text(114.164, 0.08, "IGKV1OR2-108", ha="center", va="bottom", fontsize=5.5, fontstyle="italic", color="#444444")
ax_c2.axvspan(114.065, 114.115, color=C_POS_LT, alpha=0.22)
ax_c2.set_ylim(0, 1)
ax_c2.set_yticks([])
ax_c2.set_xticks([114.00, 114.05, 114.10, 114.15])
ax_c2.set_xticklabels(["114.00", "114.05", "114.10", "114.15"])
ax_c2.spines["left"].set_visible(False)
ax_c2.set_xlabel("Chromosome 2 position (Mb, GRCh37)")

# Panel d: Olink plasma PWAS volcano
ax_d = fig.add_subplot(gs_bot[1])
pwas["neglogp"] = -np.log10(pwas["pos_p"].clip(lower=1e-20))
bonf_p = -np.log10(0.05 / 1459)

sig_p = pwas["neglogp"] >= bonf_p
nom_p = (pwas["pos_p"] < 0.0005) & ~sig_p
bg_p = ~(sig_p | nom_p)

ax_d.scatter(pwas.loc[bg_p, "pos_beta"], pwas.loc[bg_p, "neglogp"], s=5.5, color="#cccccc", alpha=0.65, edgecolors="none", rasterized=True)
ax_d.scatter(pwas.loc[nom_p, "pos_beta"], pwas.loc[nom_p, "neglogp"], s=13, color=C_POS_LT, alpha=0.9, edgecolors="#888888", lw=0.25)
ax_d.scatter(pwas.loc[sig_p, "pos_beta"], pwas.loc[sig_p, "neglogp"], s=38, color=C_POS, edgecolors="white", lw=0.5, zorder=5)

ax_d.axhline(bonf_p, color=C_POS, lw=0.75, ls="--")
ax_d.axvline(0, color="#666666", lw=0.6, ls=":")
ax_d.text(-0.083, bonf_p + 0.14, r"Bonferroni ($P = 3.43 \times 10^{-5}$)", ha="left", va="bottom", fontsize=5.5, color=C_POS)

for prot, (dx, dy) in [("PROK1", (0.008, 0.14)), ("B4GAT1", (-0.018, 0.18)), ("ASAH2", (0.008, -0.32)), ("ITGAV", (-0.020, -0.38))]:
    hit = pwas[pwas["protein"] == prot]
    if len(hit):
        r = hit.iloc[0]
        ax_d.annotate(prot, xy=(r["pos_beta"], r["neglogp"]),
                      xytext=(r["pos_beta"] + dx, r["neglogp"] + dy),
                      fontsize=6.4 if prot == "PROK1" else 5.5,
                      fontweight="bold" if prot == "PROK1" else "normal",
                      color=C_POS if prot == "PROK1" else "#333333",
                      arrowprops=dict(arrowstyle="-", lw=0.45, color="#666666"))

ax_d.set_xlim(-0.088, 0.088)
ax_d.set_ylim(-0.1, 6.2)
ax_d.set_xlabel(r"Plasma protein association with $V_{\mathrm{pos}}$ ($\beta$)")
ax_d.set_ylabel(r"$-\log_{10}(P)$")
ax_d.set_title("Olink plasma PWAS (1,459 proteins)", fontweight="bold", pad=5)
ax_d.text(-0.20, 1.05, "d", transform=ax_d.transAxes, fontsize=11.0, fontweight="bold", ha="left", va="bottom")

fig.savefig(os.path.join(OUT_DIR, "Fig5_Genetics_PWAS.pdf"), dpi=600, bbox_inches="tight", pad_inches=0.06)
fig.savefig(os.path.join(OUT_DIR, "Fig5_Genetics_PWAS.svg"), dpi=600, bbox_inches="tight", pad_inches=0.06)
fig.savefig(os.path.join(OUT_DIR, "Fig5_Genetics_PWAS.png"), dpi=450, bbox_inches="tight", pad_inches=0.06)
plt.close(fig)
print("Exported balanced 600-DPI Fig5_Genetics_PWAS.{pdf,svg,png}")
