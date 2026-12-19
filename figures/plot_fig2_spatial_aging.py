# -*- coding: utf-8 -*-
"""
Publication-grade 100% pure-vector Figure 2 for UKB Brain Connectivity Variability:
  a: Pure-vector ggseg Glasser-360 group-averaged cortical FC variability (from original Variability Map.rtf)
  b: Pure-vector ggseg Glasser-360 unthresholded age effect t-map across all 360 parcels (age_effect_360.csv)
  c: Pure-vector ggseg Glasser-360 Bonferroni-thresholded Vpos (n=193) and Vneg (n=75) composite masks
  d: Pure-vector infinite-resolution Neurosynth cognitive decoding word cloud (exact 26 decoded terms)
  e: Pure-vector Yeo-7 network enrichment radar chart (recomputed from age_effect_360.csv + Glasser-360->Yeo-7)
  f: Pure-vector Neuromaps spatial decoding bar chart (recomputed from fig2f_data.csv, exact label binding)
"""
import os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
from matplotlib.collections import PolyCollection
from matplotlib.patches import Wedge, Patch

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.0,
    "axes.titlesize": 7.8,
    "axes.labelsize": 7.0,
    "xtick.labelsize": 6.0,
    "ytick.labelsize": 5.8,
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
OUT_DIR = "01_Submission/Figures/Main"
os.makedirs(OUT_DIR, exist_ok=True)

def draw_glasser_mask(ax, verts_list, labels_list, mask_map, ns_color="#ececec"):
    """Draw categorical Bonferroni-thresholded Vpos (+1) and Vneg (-1) cortical masks."""
    facecolors = []
    edgecolors = []
    for lbl in labels_list:
        m = mask_map.get(lbl, 0)
        if m == 1:
            facecolors.append(C_POS)
            edgecolors.append("#5a1219")
        elif m == -1:
            facecolors.append(C_NEG)
            edgecolors.append("#143b66")
        else:
            facecolors.append(ns_color)
            edgecolors.append("#cccccc" if "unknown" in lbl else "#b8b8b8")
    pc = PolyCollection(verts_list, facecolors=facecolors, edgecolors=edgecolors, linewidths=0.22, antialiased=True)
    ax.add_collection(pc)
    ax.set_xlim(-6, 448)
    ax.set_ylim(-6, 310)
    ax.set_aspect("equal")
    ax.axis("off")

def build_glasser_2x2_polygons():
    """Load ggseg Glasser-360 lateral/medial polygons and arrange in a tight 2x2 grid matching Fig 4c."""
    poly = pd.read_csv("02_Data_and_Results/results_20261215/original/glasser_ggseg_polygons.csv")
    poly["hemi"] = poly["label"].str.slice(0, 2)

    # Normalize each of the 4 views to origin, then place into 2x2 grid:
    # Top row: lh lateral (left), rh lateral (right)
    # Bot row: lh medial  (left), rh medial  (right)
    view_offsets = {
        ("lh", "lateral"): (0.0,   158.0),
        ("rh", "lateral"): (228.0, 158.0),
        ("lh", "medial"):  (0.0,   0.0),
        ("rh", "medial"):  (228.0, 0.0),
    }
    bounds = {}
    for (h, v), g in poly.groupby(["hemi", "view"]):
        bounds[(h, v)] = (g["x"].min(), g["y"].min())

    verts_list = []
    labels_list = []
    for pid, g in poly.groupby("poly_id", sort=False):
        h = g["hemi"].iloc[0]
        v = g["view"].iloc[0]
        x0, y0 = bounds[(h, v)]
        ox, oy = view_offsets[(h, v)]
        xy = np.column_stack([g["x"].values - x0 + ox, g["y"].values - y0 + oy])
        verts_list.append(xy)
        labels_list.append(g["label"].iloc[0])
    return verts_list, labels_list

def draw_glasser_map(ax, verts_list, labels_list, val_map, cmap_name, vmin, vmax, ns_color="#ececec"):
    cmap = plt.get_cmap(cmap_name)
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
    facecolors = []
    edgecolors = []
    for lbl in labels_list:
        v = val_map.get(lbl, np.nan)
        if np.isfinite(v):
            facecolors.append(cmap(norm(v)))
            edgecolors.append("#555555")
        else:
            facecolors.append(ns_color)
            edgecolors.append("#cccccc" if "unknown" in lbl else "#b8b8b8")
    pc = PolyCollection(verts_list, facecolors=facecolors, edgecolors=edgecolors, linewidths=0.22, antialiased=True)
    ax.add_collection(pc)
    ax.set_xlim(-6, 448)
    ax.set_ylim(-6, 310)
    ax.set_aspect("equal")
    ax.axis("off")

def draw_vector_wordcloud(ax):
    """Pure-vector infinite-resolution Neurosynth cognitive decoding word cloud (exact 23 decoded terms)."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 74)
    ax.axis("off")

    # (text, x, y, fontsize, color, fontweight) — cleanly spaced, zero-overlap pure-vector word cloud
    words = [
        ("sensorimotor",     48.0, 71.0,  6.2, C_POS, "normal"),
        ("heschl",           22.0, 65.5,  7.8, C_POS, "normal"),
        ("reasoning",        50.0, 64.8,  9.6, C_NEG, "normal"),
        ("autobiographical", 80.5, 65.5,  5.6, C_NEG, "normal"),
        ("theory mind",      18.5, 57.5,  8.8, C_NEG, "normal"),
        ("foot",             48.5, 54.5, 13.0, C_POS, "normal"),
        ("remembering",      78.5, 57.2,  8.6, C_NEG, "normal"),
        ("belief",           27.5, 51.0,  6.8, C_NEG, "normal"),
        ("thinking",         24.5, 44.0, 12.5, C_NEG, "normal"),
        ("vocal",            63.0, 47.0, 10.2, C_POS, "normal"),
        ("primary auditory", 85.0, 49.0,  6.2, C_POS, "normal"),
        ("touch",            53.5, 42.5,  5.6, C_POS, "normal"),
        ("episodic",         67.5, 40.5,  5.6, C_NEG, "normal"),
        ("thoughts",         86.5, 40.5,  7.8, C_NEG, "normal"),
        ("motor function",   11.5, 34.5,  5.8, C_POS, "normal"),
        ("muscle",           49.5, 32.5, 18.5, C_POS, "bold"),
        ("tones",            75.5, 35.0,  5.4, C_POS, "normal"),
        ("judgments",        87.5, 32.5,  5.8, C_NEG, "normal"),
        ("recollection",     13.5, 27.5,  7.2, C_NEG, "normal"),
        ("memory test",      86.5, 26.5,  6.0, C_NEG, "normal"),
        ("sensation",        14.0, 19.5,  7.8, C_POS, "normal"),
        ("intention",        50.0, 19.0, 14.5, C_NEG, "bold"),
        ("pain",             84.0, 19.5,  7.8, C_POS, "normal"),
        ("past",             19.5, 12.0,  6.6, C_NEG, "normal"),
        ("primary motor",    52.5,  9.8, 10.2, C_POS, "normal"),
        ("memory retrieval", 48.0,  2.5,  8.8, C_NEG, "normal"),
    ]
    for txt, x, y, fs, col, fw in words:
        ax.text(x, y, txt, ha="center", va="center", fontsize=fs, color=col, fontweight=fw, family="sans-serif")

def main():
    # 1. Load Glasser-360 ggseg polygons and 360-parcel core order
    verts_list, labels_list = build_glasser_2x2_polygons()
    core = pd.read_csv("02_Data_and_Results/results_20261215/original/glasser_core_360.csv")

    # Panel a values: original Variability Map.rtf (360 group-average variability values)
    rtf_txt = open("02_Data_and_Results/results_20261215/original/original Variability Map.rtf").read()
    mean_vals = [float(x) for x in re.findall(r"\b0\.\d+\b", rtf_txt)]
    assert len(mean_vals) == 360, f"Expected 360 values, got {len(mean_vals)}"
    mean_map = dict(zip(core["label"], mean_vals))

    # Panel b values: unthresholded age effect t-map across all 360 parcels
    # Panel c values: Bonferroni-thresholded Vpos (+1, n=193) and Vneg (-1, n=75) masks
    age = pd.read_csv("02_Data_and_Results/results_20261215/phenotypes/age_effect_360.csv")
    age["roi_idx"] = age["region"].str.extract(r"(\d+)").astype(int)
    age = age.sort_values("roi_idx").reset_index(drop=True)
    bonf = 0.05 / 360.0
    age_t_all_map = dict(zip(core["label"], age["t"]))
    mask_code = np.where((age["p"] < bonf) & (age["t"] > 0), 1,
                np.where((age["p"] < bonf) & (age["t"] < 0), -1, 0))
    mask_map = dict(zip(core["label"], mask_code))
    n_pos = int((mask_code == 1).sum())
    n_neg = int((mask_code == -1).sum())
    n_ns = int((mask_code == 0).sum())
    print(f"Panel c masks: Vpos={n_pos}, Vneg={n_neg}, n.s.={n_ns}")

    # Panel e: Glasser-360 -> Yeo-7 enrichment
    with open("02_Data_and_Results/results_20261215/original/hcp_mmp10_yeo7_modes.txt") as f:
        lines = [l.strip() for l in f if l.strip()]
    yeo_raw = [int(re.search(r"_ROI_(\d+)_", l).group(1)) for l in lines]
    yeo_l_first = yeo_raw[180:] + yeo_raw[:180]
    age["yeo7"] = yeo_l_first
    age["is_pos"] = (age["p"] < bonf) & (age["t"] > 0)
    age["is_neg"] = (age["p"] < bonf) & (age["t"] < 0)

    yeo_spec = [
        (3, "DAN", "#00760e"),
        (2, "SMN", "#4682b4"),
        (1, "VN",  "#781286"),
        (7, "DMN", "#cd3e4e"),
        (6, "FPN", "#e69422"),
        (5, "LN",  "#c4d87a"),
        (4, "VAN", "#c43afa"),
    ]
    pos_props = [float(age[age["yeo7"] == code]["is_pos"].mean()) * 100.0 for code, _, _ in yeo_spec]
    neg_props = [float(age[age["yeo7"] == code]["is_neg"].mean()) * 100.0 for code, _, _ in yeo_spec]

    # Panel f: Neuromaps spin-significant maps
    nm = pd.read_csv("02_Data_and_Results/neuromaps/fig2f_data.csv")
    label_clean = {
        "margulies2016|fcgradient03": "Gradient 03",
        "VAChT (FEOBV, Aghourian)": "VAChT (Aghourian)",
        "VAChT (FEOBV, Bedard)": "VAChT (Bedard)",
        "5-HTT (DASB, Savli)": "5-HTT (Savli)",
        "Inter-subject variability": "Inter-subj. variability",
        "Evolutionary expansion": "Evolutionary exp.",
    }
    nm["clean_label"] = nm["label"].replace(label_clean)
    nm = nm.sort_values("correlation", ascending=True).reset_index(drop=True)

    # Assemble 2x3 Figure 2 (top row: 3 identical-width ggseg cortical maps a, b, c)
    fig = plt.figure(figsize=(9.3, 5.65))
    gs_outer = gridspec.GridSpec(2, 1, height_ratios=[1.02, 1.08], hspace=0.34)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs_outer[0], width_ratios=[1.0, 1.0, 1.0], wspace=0.14)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs_outer[1], width_ratios=[1.06, 0.98, 0.88], wspace=0.45)

    # --- Panel a: Pure-vector ggseg Glasser-360 Group-averaged FC variability ---
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_top[0], height_ratios=[1.0, 0.13], hspace=0.04)
    ax_a = fig.add_subplot(gs_a[0])
    draw_glasser_map(ax_a, verts_list, labels_list, mean_map, cmap_name="Spectral_r", vmin=0.51, vmax=0.90)
    ax_a.set_title("Group-averaged FC variability", fontweight="bold", pad=5)
    ax_a.text(-0.06, 1.06, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    ax_acb = fig.add_subplot(gs_a[1])
    sm_a = plt.cm.ScalarMappable(cmap="Spectral_r", norm=mcolors.Normalize(vmin=0.51, vmax=0.90))
    sm_a.set_array([])
    cb_a = fig.colorbar(sm_a, cax=ax_acb, orientation="horizontal")
    cb_a.set_ticks([0.51, 0.70, 0.90])
    cb_a.set_ticklabels(["0.51", "0.70", "0.90"])
    cb_a.ax.tick_params(labelsize=5.8, length=2.2, pad=1.5)
    cb_a.outline.set_linewidth(0.5)
    cb_a.set_label("Mean variability", fontsize=6.2, labelpad=1.5)
    pos_a = ax_acb.get_position()
    ax_acb.set_position([pos_a.x0 + 0.032, pos_a.y0 + 0.008, pos_a.width - 0.064, 0.013])

    # --- Panel b: Pure-vector ggseg Glasser-360 Unthresholded Age effect t-map ---
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_top[1], height_ratios=[1.0, 0.13], hspace=0.04)
    ax_b = fig.add_subplot(gs_b[0])
    draw_glasser_map(ax_b, verts_list, labels_list, age_t_all_map, cmap_name="RdBu_r", vmin=-30, vmax=30)
    ax_b.set_title("Age effect on FC variability", fontweight="bold", pad=5)
    ax_b.text(-0.06, 1.06, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    ax_bcb = fig.add_subplot(gs_b[1])
    sm_b = plt.cm.ScalarMappable(cmap="RdBu_r", norm=mcolors.Normalize(vmin=-30, vmax=30))
    sm_b.set_array([])
    cb_b = fig.colorbar(sm_b, cax=ax_bcb, orientation="horizontal")
    cb_b.set_ticks([-30, 0, 30])
    cb_b.set_ticklabels(["−30", "0", "+30"])
    cb_b.ax.tick_params(labelsize=5.8, length=2.2, pad=1.5)
    cb_b.outline.set_linewidth(0.5)
    cb_b.set_label("Age effect (unthresholded t)", fontsize=6.2, labelpad=1.5)
    pos_b = ax_bcb.get_position()
    ax_bcb.set_position([pos_b.x0 + 0.032, pos_b.y0 + 0.008, pos_b.width - 0.064, 0.013])

    # --- Panel c: Pure-vector ggseg Glasser-360 Thresholded Vpos / Vneg composite masks ---
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_top[2], height_ratios=[1.0, 0.13], hspace=0.04)
    ax_c = fig.add_subplot(gs_c[0])
    draw_glasser_mask(ax_c, verts_list, labels_list, mask_map)
    ax_c.set_title(r"Thresholded $V_{\mathrm{pos}}$ & $V_{\mathrm{neg}}$ masks", fontweight="bold", pad=5)
    ax_c.text(-0.06, 1.06, "c", transform=ax_c.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    ax_cleg = fig.add_subplot(gs_c[1])
    ax_cleg.axis("off")
    handles_c = [
        Patch(facecolor=C_POS, edgecolor="#5a1219", lw=0.4, label=rf"$V_{{\mathrm{{pos}}}}$ (n={n_pos})"),
        Patch(facecolor=C_NEG, edgecolor="#143b66", lw=0.4, label=rf"$V_{{\mathrm{{neg}}}}$ (n={n_neg})"),
        Patch(facecolor="#ececec", edgecolor="#aaaaaa", lw=0.4, label=f"n.s. (n={n_ns})"),
    ]
    ax_cleg.legend(handles=handles_c, loc="center", ncol=3, fontsize=5.6, handlelength=0.95, handletextpad=0.35, columnspacing=0.75)
    ax_cleg.text(0.5, -0.22, r"Bonferroni $P < 1.39 \times 10^{-4}$ (360 parcels)",
                 transform=ax_cleg.transAxes, ha="center", va="top", fontsize=5.5, color="#444444")

    # --- Panel d: Pure-vector Neurosynth cognitive decoding word cloud ---
    ax_d = fig.add_subplot(gs_bot[0])
    draw_vector_wordcloud(ax_d)
    ax_d.set_title("Neurosynth cognitive decoding", fontweight="bold", pad=6)
    ax_d.text(-0.06, 1.06, "d", transform=ax_d.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")
    ax_d.text(0.5, -0.07, "Red: age-increasing (Vpos)   |   Blue: age-decreasing (Vneg)",
              transform=ax_d.transAxes, ha="center", va="top", fontsize=5.5, color="#444444")

    # --- Panel e: Pure-vector Yeo-7 enrichment radar chart ---
    ax_e = fig.add_subplot(gs_bot[1], aspect="equal")
    ax_e.axis("off")
    ax_e.set_xlim(-1.42, 1.42)
    ax_e.set_ylim(-1.42, 1.46)
    ax_e.set_title("Yeo-7 network enrichment", fontweight="bold", pad=6)
    ax_e.text(-0.14, 1.06, "e", transform=ax_e.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    n_net = len(yeo_spec)
    angles_deg = [90.0 - i * (360.0 / n_net) for i in range(n_net)]
    angles_rad = [np.deg2rad(a) for a in angles_deg]

    t_circ = np.linspace(0, 2 * np.pi, 200)
    for frac, lbl in [(0.25, "25%"), (0.50, "50%"), (0.75, "75%"), (1.00, "100%")]:
        ax_e.plot(frac * np.cos(t_circ), frac * np.sin(t_circ), color="#cccccc", lw=0.55, ls="--", zorder=1)
        ax_e.text(frac - 0.025, -0.05, lbl, fontsize=4.5, color="#555555", ha="right", va="top")

    for ang in angles_rad:
        ax_e.plot([0, np.cos(ang)], [0, np.sin(ang)], color="#e0e0e0", lw=0.5, zorder=1)

    half_step = 180.0 / n_net
    for (_, name, col), a_deg, a_rad in zip(yeo_spec, angles_deg, angles_rad):
        w = Wedge((0, 0), r=1.13, theta1=a_deg - half_step, theta2=a_deg + half_step,
                  width=0.075, facecolor=col, edgecolor="white", lw=0.8, zorder=3)
        ax_e.add_patch(w)
        lx, ly = 1.29 * np.cos(a_rad), 1.29 * np.sin(a_rad)
        ax_e.text(lx, ly, name, ha="center", va="center", fontsize=6.4, fontweight="bold", color="#222222")

    def plot_poly(vals_pct, col, z):
        rs = [v / 100.0 for v in vals_pct]
        xs = [r * np.cos(a) for r, a in zip(rs, angles_rad)] + [rs[0] * np.cos(angles_rad[0])]
        ys = [r * np.sin(a) for r, a in zip(rs, angles_rad)] + [rs[0] * np.sin(angles_rad[0])]
        ax_e.fill(xs, ys, facecolor=col, alpha=0.28, edgecolor=col, lw=1.35, zorder=z)
        ax_e.scatter(xs[:-1], ys[:-1], s=14, color=col, edgecolors="white", lw=0.4, zorder=z + 1)

    plot_poly(pos_props, C_POS, z=4)
    plot_poly(neg_props, C_NEG, z=5)

    handles_e = [
        Patch(facecolor=C_POS, alpha=0.45, edgecolor=C_POS, lw=1.0, label=r"$V_{\mathrm{pos}}$ (% Bonf.)"),
        Patch(facecolor=C_NEG, alpha=0.45, edgecolor=C_NEG, lw=1.0, label=r"$V_{\mathrm{neg}}$ (% Bonf.)"),
    ]
    ax_e.legend(handles=handles_e, loc="lower center", bbox_to_anchor=(0.5, -0.10), ncol=2, fontsize=5.5, handlelength=1.1, columnspacing=0.9)

    # --- Panel f: Pure-vector Neuromaps spatial decoding ---
    ax_f = fig.add_subplot(gs_bot[2])
    y_pos = np.arange(len(nm))
    colors_f = [C_POS if r > 0 else C_NEG for r in nm["correlation"]]
    ax_f.barh(y_pos, nm["correlation"], height=0.68, color=colors_f, alpha=0.88, edgecolor="none")
    ax_f.axvline(0, color="#333333", lw=0.7)

    for i, row in nm.iterrows():
        r = row["correlation"]
        p = row["p"]
        stars = "***" if p < 0.001 else ("**" if p < 0.01 else "*")
        dx = 0.025 if r > 0 else -0.025
        ha = "left" if r > 0 else "right"
        ax_f.text(r + dx, i, stars, va="center", ha=ha, fontsize=5.3, color="#333333")

    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(nm["clean_label"], fontsize=5.3)
    ax_f.set_xlim(-0.78, 0.72)
    ax_f.set_xticks([-0.6, -0.3, 0.0, 0.3, 0.6])
    ax_f.set_xlabel("Spatial correlation (r)", fontsize=6.6)
    ax_f.set_title("Neuromaps spatial decoding", fontweight="bold", pad=6)
    ax_f.text(-0.56, 1.06, "f", transform=ax_f.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    for ext in ("pdf", "svg"):
        fig.savefig(os.path.join(OUT_DIR, f"Fig2_Spatial_Aging.{ext}"), bbox_inches="tight", pad_inches=0.07)
    fig.savefig(os.path.join(OUT_DIR, "Fig2_Spatial_Aging.png"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print(f"Exported pure-vector ggseg {OUT_DIR}/Fig2_Spatial_Aging.{{pdf,svg,png}}")

if __name__ == "__main__":
    main()
