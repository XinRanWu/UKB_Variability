# -*- coding: utf-8 -*-
"""
Final 4-panel Figure 4 (BrainWES) for UKB Brain Connectivity Variability:
  a: Structural dissociation scatter across 547 Instance-2 IDPs (Vpos vs Vneg beta)
  b: Percentage of Bonferroni-significant IDPs by structural modality
  c: Tight 2x4 pure-vector brain maps (Bonferroni-significant regions only):
     Cortical thickness | Surface area | Cortical volume | Subcortical volume (Vpos top, Vneg bottom)
  d: 27 white matter tracts x 6 dMRI/NODDI metrics diverging heatmap (Vpos & Vneg)
"""
import os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.0,
    "axes.titlesize": 7.9,
    "axes.labelsize": 7.4,
    "xtick.labelsize": 6.2,
    "ytick.labelsize": 6.2,
    "legend.fontsize": 5.6,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 2.6,
    "ytick.major.size": 2.6,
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

ABBR_MAP = {
    "BST": "bankssts", "CACg": "caudalanteriorcingulate", "CMF": "caudalmiddlefrontal",
    "Cu": "cuneus", "En": "entorhinal", "Fu": "fusiform", "IP": "inferiorparietal",
    "IT": "inferiortemporal", "IstCg": "isthmuscingulate", "LO": "lateraloccipital",
    "LOrF": "lateralorbitofrontal", "Lg": "lingual", "MOrF": "medialorbitofrontal",
    "MT": "middletemporal", "PaH": "parahippocampal", "PaC": "paracentral",
    "Op": "parsopercularis", "Or": "parsorbitalis", "Tr": "parstriangularis",
    "PerCa": "pericalcarine", "PoC": "postcentral", "PoCg": "posteriorcingulate",
    "PreC": "precentral", "PreCu": "precuneus", "RoACg": "rostralanteriorcingulate",
    "RoMF": "rostralmiddlefrontal", "SF": "superiorfrontal", "SP": "superiorparietal",
    "ST": "superiortemporal", "SM": "supramarginal", "Fp": "frontalpole",
    "TrT": "transversetemporal", "Ins": "insula",
}

ASEG_MAP = {
    "Vol_WB_BS_2_0":     "Brain-Stem",
    "Vol_L_Tha_2_0":     "Left-Thalamus",
    "Vol_R_Tha_2_0":     "Right-Thalamus",
    "Vol_L_Cau_2_0":     "Left-Caudate",
    "Vol_R_Cau_2_0":     "Right-Caudate",
    "Vol_L_Put_2_0":     "Left-Putamen",
    "Vol_R_Put_2_0":     "Right-Putamen",
    "Vol_L_Pal_2_0":     "Left-Pallidum",
    "Vol_R_Pal_2_0":     "Right-Pallidum",
    "Vol_L_Hipp_2_0":    "Left-Hippocampus",
    "Vol_R_Hipp_2_0":    "Right-Hippocampus",
    "Vol_L_Amy_2_0":     "Left-Amygdala",
    "Vol_R_Amy_2_0":     "Right-Amygdala",
    "Vol_L_NAcc_2_0":    "Left-Accumbens-area",
    "Vol_R_NAcc_2_0":    "Right-Accumbens-area",
    "Vol_L_VentDC_2_0":  "Left-VentralDC",
    "Vol_R_VentDC_2_0":  "Right-VentralDC",
    "Vol_L_Cb_2_0":      "Left-Cerebellum-Cortex",
    "Vol_R_Cb_2_0":      "Right-Cerebellum-Cortex",
}

def prepare_dk_layout(poly_csv):
    """Tight 2x2 cortical hemisphere layout (L-lat, R-lat top; L-med, R-med bottom)."""
    df = pd.read_csv(poly_csv)
    df = df[df["view"].isin(["lateral", "medial"])].copy()
    slots = {
        ("left", "lateral"):  (0.00, 1.08),
        ("right", "lateral"): (1.52, 1.08),
        ("left", "medial"):   (0.00, 0.00),
        ("right", "medial"):  (1.52, 0.00),
    }
    polys = []
    for (h, v), (ox, oy) in slots.items():
        sub = df[(df["hemi"] == h) & (df["view"] == v)].copy()
        xmin, xmax = sub["x"].min(), sub["x"].max()
        ymin, ymax = sub["y"].min(), sub["y"].max()
        scale = 1.0 / max(ymax - ymin, 1e-6)
        sub["nx"] = (sub["x"] - xmin) * scale + ox
        sub["ny"] = (sub["y"] - ymin) * scale + oy
        for (lbl, grp, subg), gdf in sub.groupby(["label", "group", "subgroup"], sort=False):
            coords = gdf[["nx", "ny"]].values
            if len(coords) >= 3:
                polys.append((lbl, coords))
    return polys

def prepare_aseg_layout(aseg_csv):
    """Tight 2x2 subcortical layout (coronal_1, coronal_2 top; sagittal, axial_4 bottom) matching DK footprint."""
    df = pd.read_csv(aseg_csv)
    views_slots = {
        "coronal_1": (0.18, 1.08),
        "coronal_2": (1.68, 1.08),
        "sagittal":  (0.10, 0.00),
        "axial_4":   (1.68, 0.00),
    }
    polys = []
    for v, (ox, oy) in views_slots.items():
        sub = df[df["view"] == v].copy()
        if len(sub) == 0:
            continue
        xmin, xmax = sub["x"].min(), sub["x"].max()
        ymin, ymax = sub["y"].min(), sub["y"].max()
        scale = 0.98 / max(ymax - ymin, 1e-6)
        sub["nx"] = (sub["x"] - xmin) * scale + ox
        sub["ny"] = (sub["y"] - ymin) * scale + oy
        for (lbl, grp, subg), gdf in sub.groupby(["label", "group", "subgroup"], sort=False):
            coords = gdf[["nx", "ny"]].values
            if len(coords) >= 3:
                polys.append((lbl, coords))
    return polys

def draw_brain_panel(ax, polys, val_dict, cmap, norm, is_aseg=False):
    patches_bg, patches_ns, patches_sig, colors_sig = [], [], [], []
    for lbl, coords in polys:
        poly = Polygon(coords, closed=True)
        if is_aseg and (lbl == "cortex_" or str(lbl).startswith("CC_") or "choroid" in str(lbl) or "vessel" in str(lbl) or "Optic" in str(lbl)):
            patches_bg.append(poly)
            continue
        val = val_dict.get(lbl, np.nan)
        if np.isfinite(val):
            patches_sig.append(poly)
            colors_sig.append(cmap(norm(val)))
        else:
            patches_ns.append(poly)
    if patches_bg:
        ax.add_collection(PatchCollection(patches_bg, facecolor="#F5F5F5", edgecolor="#CCCCCC", linewidths=0.14, zorder=0))
    if patches_ns:
        ax.add_collection(PatchCollection(patches_ns, facecolor="#EAEAEA", edgecolor="#777777", linewidths=0.18, zorder=1))
    if patches_sig:
        ax.add_collection(PatchCollection(patches_sig, facecolor=colors_sig, edgecolor="#333333", linewidths=0.22, zorder=2))
    ax.set_xlim(-0.04, 3.06)
    ax.set_ylim(-0.04, 2.12)
    ax.set_aspect("equal")
    ax.axis("off")

def main():
    br = pd.read_csv("02_Data_and_Results/results_20261215/structure/SM_T5_BrainWES.csv")
    dk_polys = prepare_dk_layout("/Users/xinranwu/.gemini/antigravity/brain/b089179f-c216-41fe-ae40-3b5c19af4430/scratch/dk_polygons.csv")
    aseg_polys = prepare_aseg_layout("/Users/xinranwu/.gemini/antigravity/brain/b089179f-c216-41fe-ae40-3b5c19af4430/scratch/aseg_polygons.csv")

    def map_family(c):
        if c == "cortical_thickness": return "Cortical thickness"
        if c == "cortical_area": return "Cortical area"
        if c == "cortical_volume": return "Cortical volume"
        if c == "white_matter_hyperintensity": return "WMH"
        if c in ("FA", "MD", "MO", "L1", "L2", "L3", "ICVF", "ISOVF", "OD"): return "White matter dMRI"
        return "Subcortical & global"

    br["family"] = br["class"].map(map_family)

    def get_cort_dict(prefix, exp, p_thresh=None):
        d = {}
        for hu, hl in [("L", "lh"), ("R", "rh")]:
            for ab, dk_name in ABBR_MAP.items():
                hit = br[br["idp"] == f"{prefix}_{hu}_{ab}_2_0"]
                if len(hit) == 1:
                    r = hit.iloc[0]
                    ok = (r["pos_p_bonf"] < 0.05) if (exp == "Vpos" and p_thresh is None) else (
                         (r["neg_p_bonf"] < 0.05) if (exp == "Vneg" and p_thresh is None) else (
                         (r["pos_p"] < p_thresh) if exp == "Vpos" else (r["neg_p"] < p_thresh)))
                    if ok:
                        d[f"{hl}_{dk_name}"] = float(r["pos_beta"] if exp == "Vpos" else r["neg_beta"])
        return d

    def get_aseg_dict(exp):
        d = {}
        p_th = 0.05 / len(ASEG_MAP)  # family-wise Bonferroni across 19 subcortical structures
        for idp_name, aseg_lbl in ASEG_MAP.items():
            hit = br[br["idp"] == idp_name]
            if len(hit) == 1:
                r = hit.iloc[0]
                p = r["pos_p"] if exp == "Vpos" else r["neg_p"]
                if p < p_th:
                    d[aseg_lbl] = float(r["pos_beta"] if exp == "Vpos" else r["neg_beta"])
        return d

    brain_cmap = LinearSegmentedColormap.from_list("rdbu_nat", ["#2166ac", "#67a9cf", "#f7f7f7", "#ef8a62", "#b2182b"])
    brain_norm = Normalize(vmin=-0.065, vmax=0.065)

    fig = plt.figure(figsize=(7.6, 9.4))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.02, 1.18, 1.15], width_ratios=[1.12, 0.96],
                           hspace=0.30, wspace=0.34)

    # =========================================================================
    # PANEL A: Dissociation scatter across 547 IDPs
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    fam_colors = {
        "Cortical thickness": "#e66101",
        "Cortical area": "#fdb863",
        "Cortical volume": "#b2182b",
        "WMH": "#000000",
        "White matter dMRI": "#2166ac",
        "Subcortical & global": "#5e3c99",
    }
    for fam, col in fam_colors.items():
        sub = br[br["family"] == fam]
        sz = 26 if fam in ("WMH", "Cortical volume") else 9.5
        ax_a.scatter(sub["pos_beta"], sub["neg_beta"], s=sz, color=col, alpha=0.80,
                     edgecolors="white" if fam == "WMH" else "none", lw=0.4, label=fam, zorder=5 if fam == "WMH" else 3)

    ax_a.axhline(0, color="#666666", lw=0.65, ls="--")
    ax_a.axvline(0, color="#666666", lw=0.65, ls="--")
    ax_a.set_xlim(-0.125, 0.125)
    ax_a.set_ylim(-0.105, 0.102)
    ax_a.set_xlabel(r"$V_{\mathrm{pos}}$ association ($\beta$)")
    ax_a.set_ylabel(r"$V_{\mathrm{neg}}$ association ($\beta$)")
    ax_a.set_title("Structural dissociation across 547 Instance-2 IDPs", fontweight="bold", pad=5)

    for idp_code, lbl, (dx, dy) in [
        ("WMHyperInt_WB_Total_2_0", "WMH volume", (0.015, -0.024)),
        ("Vol_WB_BSegNVS_2_0", "Brainstem/4th vent.", (-0.062, 0.055)),
        ("OD_R_ATR_2_0", "R ATR (OD)", (0.025, 0.008)),
        ("L1_R_ATR_2_0", "R ATR (L1)", (-0.012, -0.018)),
    ]:
        hit = br[br["idp"] == idp_code]
        if len(hit):
            r = hit.iloc[0]
            ax_a.annotate(lbl, xy=(r["pos_beta"], r["neg_beta"]),
                          xytext=(r["pos_beta"] + dx, r["neg_beta"] + dy),
                          fontsize=5.5, color="#111111", fontweight="bold" if "WMH" in lbl else "normal",
                          arrowprops=dict(arrowstyle="-", lw=0.5, color="#444444"))
    ax_a.legend(loc="lower left", fontsize=5.2, ncol=2, handletextpad=0.25, columnspacing=0.5,
                frameon=True, facecolor="white", edgecolor="none", framealpha=0.88)
    ax_a.text(-0.16, 1.05, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # =========================================================================
    # PANEL B: Significant IDPs by structural modality
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    cls_order = ["cortical_thickness", "cortical_area", "FA", "ICVF", "ISOVF", "MD", "OD", "L1", "other"]
    cls_labels = ["Cortical thick.", "Cortical area", "WM FA", "WM ICVF", "WM ISOVF", "WM MD", "WM OD", "WM L1", "Subcort./Global"]
    pos_pct, neg_pct = [], []
    for cl in cls_order:
        sub = br[br["class"] == cl]
        n = len(sub)
        pos_pct.append(100.0 * (sub["pos_p_bonf"] < 0.05).sum() / max(n, 1))
        neg_pct.append(100.0 * (sub["neg_p_bonf"] < 0.05).sum() / max(n, 1))
    y = np.arange(len(cls_order))
    h = 0.36
    ax_b.barh(y + h/2, pos_pct, height=h, color=C_POS, alpha=0.88, label=r"$V_{\mathrm{pos}}$ (404/547)")
    ax_b.barh(y - h/2, neg_pct, height=h, color=C_NEG, alpha=0.88, label=r"$V_{\mathrm{neg}}$ (232/547)")
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(cls_labels, fontsize=6.1)
    ax_b.set_xlim(0, 108)
    ax_b.set_ylim(-0.7, len(cls_order) + 0.65)
    ax_b.set_xlabel("Bonferroni-significant IDPs (%)")
    ax_b.set_title("Significant IDPs by structural modality", fontweight="bold", pad=5)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=5.5, handletextpad=0.3, columnspacing=0.8)
    ax_b.text(-0.24, 1.05, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # =========================================================================
    # PANEL C: Tight 2x4 Pure-Vector Brain Maps (Thickness | Area | Volume | Subcortical)
    # =========================================================================
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 4, subplot_spec=gs[1, :], hspace=0.14, wspace=0.04)
    col_specs = [
        ("Cortical thickness", "dk",   "Thickness", None,      66),
        ("Surface area",       "dk",   "Area",      None,      66),
        ("Cortical volume",    "dk",   "Vol",       0.05 / 66, 66),
        ("Subcortical volume", "aseg", None,        None,      19),
    ]
    for r_idx, (exp, exp_lbl, exp_col) in enumerate([("Vpos", r"$V_{\mathrm{pos}}$", C_POS), ("Vneg", r"$V_{\mathrm{neg}}$", C_NEG)]):
        for c_idx, (m_title, kind, pref, p_th, n_tot) in enumerate(col_specs):
            ax_m = fig.add_subplot(gs_c[r_idx, c_idx])
            if kind == "dk":
                vdict = get_cort_dict(pref, exp, p_th)
                draw_brain_panel(ax_m, dk_polys, vdict, brain_cmap, brain_norm, is_aseg=False)
            else:
                vdict = get_aseg_dict(exp)
                draw_brain_panel(ax_m, aseg_polys, vdict, brain_cmap, brain_norm, is_aseg=True)
            if r_idx == 0:
                ax_m.set_title(m_title, fontsize=7.5, fontweight="bold", pad=3)
            ax_m.text(0.5, -0.02, f"{len(vdict)}/{n_tot} sig.", transform=ax_m.transAxes,
                      ha="center", va="top", fontsize=5.4, color="#444444")
            if c_idx == 0:
                ax_m.text(-0.07, 0.5, exp_lbl, transform=ax_m.transAxes, fontsize=7.8,
                          fontweight="bold", color=exp_col, ha="right", va="center")
            if r_idx == 0 and c_idx == 0:
                ax_m.text(-0.24, 1.10, "c", transform=ax_m.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    sm_c = ScalarMappable(cmap=brain_cmap, norm=brain_norm)
    sm_c.set_array([])
    cbar_c = fig.add_axes([0.922, 0.395, 0.013, 0.24])
    cb_c = fig.colorbar(sm_c, cax=cbar_c)
    cb_c.set_label(r"Gray matter $\beta$ (Bonf. sig.)", fontsize=6.1)
    cb_c.set_ticks([-0.06, -0.03, 0, 0.03, 0.06])
    cb_c.ax.tick_params(labelsize=5.5)

    # =========================================================================
    # PANEL D: White matter tract microstructure heatmap (27 tracts x 6 metrics)
    # =========================================================================
    metrics = ["FA", "MD", "ICVF", "ISOVF", "OD", "L1"]
    dmri = br[br["class"].isin(metrics)].copy()
    dmri["tract"] = dmri["idp"].apply(lambda s: re.sub(r"^(FA|MD|ICVF|ISOVF|OD|L1)_", "", s).replace("_2_0", ""))
    tracts = sorted(dmri["tract"].unique())

    mat_pos = pd.DataFrame(np.nan, index=metrics, columns=tracts)
    mat_neg = pd.DataFrame(np.nan, index=metrics, columns=tracts)
    sig_pos_m = pd.DataFrame(False, index=metrics, columns=tracts)
    sig_neg_m = pd.DataFrame(False, index=metrics, columns=tracts)
    for _, r in dmri.iterrows():
        mat_pos.loc[r["class"], r["tract"]] = r["pos_beta"]
        mat_neg.loc[r["class"], r["tract"]] = r["neg_beta"]
        sig_pos_m.loc[r["class"], r["tract"]] = (r["pos_p_bonf"] < 0.05)
        sig_neg_m.loc[r["class"], r["tract"]] = (r["neg_p_bonf"] < 0.05)

    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[2, :], hspace=0.14)
    ax_d1 = fig.add_subplot(gs_d[0])
    ax_d2 = fig.add_subplot(gs_d[1])
    vmax = 0.085
    im1 = ax_d1.imshow(mat_pos.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax_d2.imshow(mat_neg.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")

    for ax_h, sig_df, tag, col in [(ax_d1, sig_pos_m, r"$V_{\mathrm{pos}}$", C_POS),
                                   (ax_d2, sig_neg_m, r"$V_{\mathrm{neg}}$", C_NEG)]:
        ax_h.set_yticks(np.arange(len(metrics)))
        ax_h.set_yticklabels(metrics, fontsize=5.9)
        ax_h.text(-0.08, 0.5, tag, transform=ax_h.transAxes, fontsize=7.5, fontweight="bold",
                  color=col, ha="right", va="center")
        for i in range(len(metrics)):
            for j in range(len(tracts)):
                if sig_df.iloc[i, j]:
                    ax_h.text(j, i, "•", ha="center", va="center", fontsize=6.2, color="#111111")
        for sp in ax_h.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.5)

    ax_d1.set_xticks([])
    ax_d1.set_title("White matter tract microstructure across 27 tracts (• Bonferroni P < 0.05)", fontweight="bold", pad=5)
    ax_d2.set_xticks(np.arange(len(tracts)))
    ax_d2.set_xticklabels([t.replace("_", " ") for t in tracts], rotation=52, ha="right", fontsize=5.4)
    ax_d1.text(-0.10, 1.08, "d", transform=ax_d1.transAxes, fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    cbar_d = fig.add_axes([0.922, 0.11, 0.013, 0.22])
    cb_d = fig.colorbar(im1, cax=cbar_d)
    cb_d.set_label(r"WM $\beta$", fontsize=6.1)
    cb_d.ax.tick_params(labelsize=5.5)

    for ext in ("pdf", "svg"):
        fig.savefig(os.path.join(OUT_DIR, f"Fig4_BrainWES.{ext}"), bbox_inches="tight", pad_inches=0.07)
    fig.savefig(os.path.join(OUT_DIR, "Fig4_BrainWES.png"), dpi=300, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    print(f"Exported tight 4-column {OUT_DIR}/Fig4_BrainWES.{{pdf,svg,png}}")

if __name__ == "__main__":
    main()
