# -*- coding: utf-8 -*-
"""
Sleek, Low-Text, Large-Font Graphical Abstract / Conceptual Schematic:
Bidirectional Aging of Functional Connectivity Variability (Vpos vs Vneg).
100% pure-vector with large ggseg Glasser-360 cortical maps and concise visual chips.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.collections import PolyCollection

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_POS = "#b2182b"
C_POS_BG = "#fdf2f3"
C_POS_CHIP = "#f9dfe2"
C_POS_BD = "#dfa3aa"

C_NEG = "#2166ac"
C_NEG_BG = "#f1f6fb"
C_NEG_CHIP = "#dce9f5"
C_NEG_BD = "#9dbfe0"

C_DARK = "#1f2933"
C_MID = "#4a5568"

OUT_DIR = "01_Submission/Figures/Main"
os.makedirs(OUT_DIR, exist_ok=True)

def load_lateral_glasser_polys():
    poly = pd.read_csv("02_Data_and_Results/results_20261215/original/glasser_ggseg_polygons.csv")
    core = pd.read_csv("02_Data_and_Results/results_20261215/original/glasser_core_360.csv")
    age = pd.read_csv("02_Data_and_Results/results_20261215/phenotypes/age_effect_360.csv")
    age["roi_idx"] = age["region"].str.extract(r"(\d+)").astype(int)
    age = age.sort_values("roi_idx").reset_index(drop=True)
    bonf = 0.05 / 360.0
    mask_code = np.where((age["p"] < bonf) & (age["t"] > 0), 1,
                np.where((age["p"] < bonf) & (age["t"] < 0), -1, 0))
    mask_map = dict(zip(core["label"], mask_code))

    poly["hemi"] = poly["label"].str.slice(0, 2)
    poly = poly[poly["view"] == "lateral"].copy()
    bounds = {h: (g["x"].min(), g["y"].min()) for h, g in poly.groupby("hemi")}
    offsets = {"lh": (0.0, 0.0), "rh": (228.0, 0.0)}

    verts, lbls = [], []
    for _, g in poly.groupby("poly_id", sort=False):
        h = g["hemi"].iloc[0]
        x0, y0 = bounds[h]
        ox, oy = offsets[h]
        verts.append(np.column_stack([g["x"].values - x0 + ox, g["y"].values - y0 + oy]))
        lbls.append(g["label"].iloc[0])
    return verts, lbls, mask_map

def draw_brain(ax, verts, lbls, mask_map, target_code, active_col):
    fcs, ecs = [], []
    for l in lbls:
        if mask_map.get(l, 0) == target_code:
            fcs.append(active_col)
            ecs.append("#ffffff")
        else:
            fcs.append("#e5e8ec")
            ecs.append("#c5cbd3")
    pc = PolyCollection(verts, facecolors=fcs, edgecolors=ecs, linewidths=0.22, antialiased=True)
    ax.add_collection(pc)
    ax.set_xlim(-6, 448)
    ax.set_ylim(-6, 152)
    ax.set_aspect("equal")
    ax.axis("off")

def box(ax, x, y, w, h, fc, ec="none", lw=1.0, r=1.5, z=2):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=z
    ))

def chip(ax, cx, cy, w, h, text, fc, ec, tc, fs=8.3, bold=False, z=4):
    box(ax, cx - w / 2, cy - h / 2, w, h, fc=fc, ec=ec, lw=0.8, r=1.0, z=z)
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", color=tc, zorder=z + 1)

def arrow(ax, x1, y1, x2, y2, col, lw=1.8):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>,head_length=5.5,head_width=3.6",
        color=col, lw=lw, zorder=4
    ))

def main():
    verts, lbls, mask_map = load_lateral_glasser_polys()

    fig = plt.figure(figsize=(10.5, 6.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 105)
    ax.set_ylim(0, 64)
    ax.axis("off")

    # =========================================================================
    # TITLE
    # =========================================================================
    ax.text(52.5, 61.3, "Bidirectional Aging of Functional Connectivity Variability",
            ha="center", va="center", fontsize=14.0, fontweight="bold", color=C_DARK)
    ax.text(52.5, 58.6, "N = 36,861 UK Biobank adults  •  Opposite trajectories along the sensorimotor–association (S–A) axis",
            ha="center", va="center", fontsize=8.8, color=C_MID)

    # =========================================================================
    # TWO MAIN COLUMN CONTAINERS (Left = Vpos, Right = Vneg)
    # =========================================================================
    # Left column:  x = 2.5 .. 46.5 (w = 44.0, center = 24.5)
    # Center rail:  x = 47.5 .. 57.5 (w = 10.0, center = 52.5)
    # Right column: x = 58.5 .. 102.5 (w = 44.0, center = 80.5)

    # Header bars
    box(ax, 2.5, 51.4, 44.0, 5.2, fc=C_POS, ec="none", r=1.4, z=2)
    ax.text(24.5, 54.7, r"$\mathbf{V_{pos}}$  (Age-Increasing)", ha="center", va="center", fontsize=11.5, color="white", zorder=3)
    ax.text(24.5, 52.5, "Sensorimotor & Auditory  •  193 Parcels", ha="center", va="center", fontsize=8.2, color="#fce8ea", zorder=3)

    box(ax, 58.5, 51.4, 44.0, 5.2, fc=C_NEG, ec="none", r=1.4, z=2)
    ax.text(80.5, 54.7, r"$\mathbf{V_{neg}}$  (Age-Decreasing)", ha="center", va="center", fontsize=11.5, color="white", zorder=3)
    ax.text(80.5, 52.5, "Frontoparietal & DMN  •  75 Parcels", ha="center", va="center", fontsize=8.2, color="#e6f0fa", zorder=3)

    # Center S-A Axis emblem
    box(ax, 48.0, 51.4, 9.0, 5.2, fc="#edf2f7", ec="#cbd5e0", lw=0.9, r=1.2, z=2)
    ax.text(52.5, 54.0, "S–A\nAxis", ha="center", va="center", fontsize=9.0, fontweight="bold", color=C_DARK, zorder=3)

    # =========================================================================
    # ROW 1: LARGE CORTICAL MAPS (y = 37.4 .. 49.8, h = 12.4)
    # =========================================================================
    box(ax, 2.5, 37.4, 44.0, 12.4, fc=C_POS_BG, ec=C_POS_BD, lw=1.0, r=1.4, z=2)
    box(ax, 58.5, 37.4, 44.0, 12.4, fc=C_NEG_BG, ec=C_NEG_BD, lw=1.0, r=1.4, z=2)

    # Prominent lateral ggseg brain renders
    ax_bl = fig.add_axes([0.075, 40.6 / 64.0, 0.315, 8.6 / 64.0])
    draw_brain(ax_bl, verts, lbls, mask_map, target_code=1, active_col=C_POS)
    ax_br = fig.add_axes([0.610, 40.6 / 64.0, 0.315, 8.6 / 64.0])
    draw_brain(ax_br, verts, lbls, mask_map, target_code=-1, active_col=C_NEG)

    ax.text(24.5, 39.0, "SMN (98%)  •  VN (93%)  •  VAChT / 5-HTT",
            ha="center", va="center", fontsize=8.4, fontweight="bold", color=C_POS, zorder=3)
    ax.text(80.5, 39.0, "FPN (69%)  •  DMN (37%)  •  Gradient 01",
            ha="center", va="center", fontsize=8.4, fontweight="bold", color=C_NEG, zorder=3)

    ax.text(52.5, 43.6, "Cortical\nMaps", ha="center", va="center", fontsize=8.2, fontweight="bold", color=C_MID)
    arrow(ax, 24.5, 37.2, 24.5, 35.1, C_POS)
    arrow(ax, 80.5, 37.2, 80.5, 35.1, C_NEG)

    # =========================================================================
    # ROW 2: STRUCTURAL & MICROSTRUCTURAL SUBSTRATES (y = 26.8 .. 34.8, h = 8.0)
    # =========================================================================
    box(ax, 2.5, 26.8, 44.0, 8.0, fc=C_POS_BG, ec=C_POS_BD, lw=1.0, r=1.4, z=2)
    box(ax, 58.5, 26.8, 44.0, 8.0, fc=C_NEG_BG, ec=C_NEG_BD, lw=1.0, r=1.4, z=2)

    ax.text(24.5, 33.1, "Gray-Matter Atrophy & Vascular Load", ha="center", va="center", fontsize=9.4, fontweight="bold", color=C_POS, zorder=3)
    chip(ax, 10.5, 29.3, 13.0, 3.0, "GM Thinning ↓", C_POS_CHIP, C_POS_BD, C_DARK, fs=8.2, bold=True)
    chip(ax, 24.5, 29.3, 12.6, 3.0, "WMH ↑", C_POS_CHIP, C_POS_BD, C_DARK, fs=8.2, bold=True)
    chip(ax, 38.5, 29.3, 13.0, 3.0, "Free Water ↑", C_POS_CHIP, C_POS_BD, C_DARK, fs=8.2, bold=True)

    ax.text(80.5, 33.1, "White-Matter & Myelin Integrity", ha="center", va="center", fontsize=9.4, fontweight="bold", color=C_NEG, zorder=3)
    chip(ax, 66.5, 29.3, 13.0, 3.0, "WM FA / ICVF ↑", C_NEG_CHIP, C_NEG_BD, C_DARK, fs=8.2, bold=True)
    chip(ax, 80.5, 29.3, 12.6, 3.0, "WMH ↓", C_NEG_CHIP, C_NEG_BD, C_DARK, fs=8.2, bold=True)
    chip(ax, 94.5, 29.3, 13.0, 3.0, "Myelin ↑", C_NEG_CHIP, C_NEG_BD, C_DARK, fs=8.2, bold=True)

    ax.text(52.5, 30.8, "Brain\nStructure", ha="center", va="center", fontsize=8.2, fontweight="bold", color=C_MID)
    arrow(ax, 24.5, 26.6, 24.5, 24.5, C_POS)
    arrow(ax, 80.5, 26.6, 80.5, 24.5, C_NEG)

    # =========================================================================
    # ROW 3: GENETICS, PROTEOMICS & BIOMARKERS (y = 16.2 .. 24.2, h = 8.0)
    # =========================================================================
    box(ax, 2.5, 16.2, 44.0, 8.0, fc=C_POS_BG, ec=C_POS_BD, lw=1.0, r=1.4, z=2)
    box(ax, 58.5, 16.2, 44.0, 8.0, fc=C_NEG_BG, ec=C_NEG_BD, lw=1.0, r=1.4, z=2)

    ax.text(24.5, 22.5, "Neurovascular & Erythrocyte Pathway", ha="center", va="center", fontsize=9.4, fontweight="bold", color=C_POS, zorder=3)
    chip(ax, 10.7, 18.7, 13.8, 3.0, "Chr 2q14 (PAX8)", C_POS_CHIP, C_POS_BD, C_DARK, fs=8.0, bold=True)
    chip(ax, 24.8, 18.7, 11.4, 3.0, "PROK1 ↑", C_POS_CHIP, C_POS_BD, C_DARK, fs=8.2, bold=True)
    chip(ax, 38.6, 18.7, 13.6, 3.0, "RBC / HGB ↓", C_POS_CHIP, C_POS_BD, C_DARK, fs=8.2, bold=True)

    ax.text(80.5, 22.5, "Polygenic & Metabolic Homeostasis", ha="center", va="center", fontsize=9.4, fontweight="bold", color=C_NEG, zorder=3)
    chip(ax, 66.7, 18.7, 13.8, 3.0, r"Polygenic ($h^2$=6.9%)", C_NEG_CHIP, C_NEG_BD, C_DARK, fs=7.8, bold=True)
    chip(ax, 80.8, 18.7, 12.2, 3.0, "Glucose / TP ↓", C_NEG_CHIP, C_NEG_BD, C_DARK, fs=8.0, bold=True)
    chip(ax, 94.6, 18.7, 12.8, 3.0, "Phosphate ↑", C_NEG_CHIP, C_NEG_BD, C_DARK, fs=8.2, bold=True)

    ax.text(52.5, 20.2, "Omics &\nBlood", ha="center", va="center", fontsize=8.2, fontweight="bold", color=C_MID)
    arrow(ax, 24.5, 16.0, 24.5, 13.9, C_POS)
    arrow(ax, 80.5, 16.0, 80.5, 13.9, C_NEG)

    # =========================================================================
    # ROW 4: CLINICAL & BEHAVIORAL OUTCOMES (y = 2.6 .. 13.6, h = 11.0)
    # =========================================================================
    box(ax, 2.5, 2.6, 44.0, 11.0, fc=C_POS_BG, ec=C_POS, lw=1.4, r=1.4, z=2)
    box(ax, 58.5, 2.6, 44.0, 11.0, fc=C_NEG_BG, ec=C_NEG, lw=1.4, r=1.4, z=2)

    ax.text(24.5, 11.6, "Sensory Dedifferentiation & Vulnerability", ha="center", va="center", fontsize=9.6, fontweight="bold", color=C_POS, zorder=3)
    ax.text(24.5, 8.8, "Adiposity ↑  •  Sedentary ↑  •  Depression ↑", ha="center", va="center", fontsize=8.4, color=C_DARK, zorder=3)
    chip(ax, 24.5, 5.1, 34.0, 3.2, "↑ Incident Anxiety  (ICD-10 F41, HR = 1.32)", C_POS, C_POS, "white", fs=8.6, bold=True)

    ax.text(80.5, 11.6, "Cognitive Reserve & Vascular Resilience", ha="center", va="center", fontsize=9.6, fontweight="bold", color=C_NEG, zorder=3)
    ax.text(80.5, 8.8, "Fluid IQ ↑  •  Nervousness ↓  •  Healthy ECG", ha="center", va="center", fontsize=8.4, color=C_DARK, zorder=3)
    chip(ax, 80.5, 5.1, 35.5, 3.2, "↓ Heart Complications  (ICD-10 I51, HR = 0.79)", C_NEG, C_NEG, "white", fs=8.6, bold=True)

    ax.text(52.5, 8.1, "Clinical\nImpact", ha="center", va="center", fontsize=8.2, fontweight="bold", color=C_MID)

    for ext in ("pdf", "svg"):
        fig.savefig(os.path.join(OUT_DIR, f"Graphical_Abstract_Vpos_Vneg.{ext}"), bbox_inches="tight", pad_inches=0.08)
    fig.savefig(os.path.join(OUT_DIR, "Graphical_Abstract_Vpos_Vneg.png"), dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print(f"Exported sleek Graphical Abstract {OUT_DIR}/Graphical_Abstract_Vpos_Vneg.{{pdf,svg,png}}")

if __name__ == "__main__":
    main()
