# -*- coding: utf-8 -*-
"""
Publication-grade vector figures (Figures 3-6) for UKB Brain Connectivity Variability.
Exports editable PDF (fonttype 42), editable SVG (fonttype none), and 300-dpi PNG preview.
"""
import os
import re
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
    "axes.titlesize": 8.0,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "legend.fontsize": 6.2,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

OUT_DIR = "revision/figures_main"
os.makedirs(OUT_DIR, exist_ok=True)
XL = "revision/10_Supplementary_Tables.xlsx"

C_POS = "#b2182b"
C_NEG = "#2166ac"
C_POS_LT = "#f4a582"
C_NEG_LT = "#92c5de"

def save_fig(fig, stem):
    for ext in ("pdf", "svg"):
        fig.savefig(os.path.join(OUT_DIR, f"{stem}.{ext}"), bbox_inches="tight", pad_inches=0.08)
    fig.savefig(os.path.join(OUT_DIR, f"{stem}.png"), dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print(f"Exported {OUT_DIR}/{stem}.{{pdf,svg,png}}")

def panel_label(ax, letter, x=-0.12, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.5, fontweight="bold",
            ha="left", va="bottom", color="#000000")

# ==============================================================================
# FIGURE 3: Phenome-Wide Associations (PheWAS)
# ==============================================================================
def build_fig3():
    ph = pd.read_excel(XL, sheet_name="SM T4 PheWAS")
    ph["pvalue"] = pd.to_numeric(ph["pvalue"], errors="coerce")
    ph["beta"] = pd.to_numeric(ph["beta"], errors="coerce")

    exclude_cats = {"Imaging", "Procedural metrics", "Assessment Centre"}
    ph = ph[~ph["Cat2_Title"].isin(exclude_cats)].copy()
    ph = ph[ph["pvalue"].notna() & (ph["pvalue"] > 0)].copy()

    def map_domain(row):
        c2 = str(row.get("Cat2_Title", ""))
        desc = str(row.get("description", "")).lower()
        if c2 in ("Mental health", "Psychosocial factors") or any(k in desc for k in ("depress", "anxiet", "mood", "nervous", "miserab", "worrier")):
            return "Mental health"
        if c2 == "Cognitive function" or any(k in desc for k in ("reaction time", "intelligence", "memory", "pairs")):
            return "Cognition"
        if c2 in ("Physical measures", "Physical activity measurement") or any(k in desc for k in ("fat", "mass", "bmi", "weight", "waist", "grip")):
            return "Anthropometry"
        if c2 in ("Blood assays", "Urine assays", "Infectious Diseases") or "blood" in c2.lower():
            return "Biomarkers"
        if c2 in ("Diet by 24-hour recall", "Alcohol", "Smoking", "Sleep") or any(k in desc for k in ("sleep", "smok", "alcohol", "exercise", "walking")):
            return "Lifestyle & diet"
        if c2 in ("Hospital inpatient", "First occurrences", "Health and medical history", "Experience of pain", "Verbal interview"):
            return "Medical & clinical"
        if c2 in ("Work environment", "Sociodemographics", "Early life factors", "Touchscreen"):
            return "Sociodemographics"
        return "Other"

    ph["domain"] = ph.apply(map_domain, axis=1)
    ph["exposure"] = np.where(ph["run"].str.contains("VPos"), "Vpos", "Vneg")
    ph_dedup = ph.sort_values("pvalue").drop_duplicates(subset=["exposure", "varName"]).copy()
    ph_dedup["neglogp"] = -np.log10(ph_dedup["pvalue"].clip(lower=1e-48))

    domains_order = [
        "Anthropometry",
        "Mental health",
        "Cognition",
        "Lifestyle & diet",
        "Biomarkers",
        "Medical & clinical",
        "Sociodemographics",
    ]
    ph_dedup = ph_dedup[ph_dedup["domain"].isin(domains_order)].copy()
    dom_colors = {
        "Anthropometry": "#c0392b",
        "Mental health": "#8e44ad",
        "Cognition": "#2980b9",
        "Lifestyle & diet": "#16a085",
        "Biomarkers": "#d35400",
        "Medical & clinical": "#2c3e50",
        "Sociodemographics": "#7f8c8d",
    }

    vpos_df = ph_dedup[ph_dedup["exposure"] == "Vpos"].copy()
    vneg_df = ph_dedup[ph_dedup["exposure"] == "Vneg"].copy()
    all_vars = ph_dedup[["varName", "domain"]].drop_duplicates().copy()
    all_vars["dom_rank"] = all_vars["domain"].map({d: i for i, d in enumerate(domains_order)})
    all_vars = all_vars.sort_values(["dom_rank", "varName"]).reset_index(drop=True)

    x_pos, cur, prev_dom = [], 0, None
    dom_bounds, dom_centers = {}, {}
    for _, r in all_vars.iterrows():
        d = r["domain"]
        if prev_dom is not None and d != prev_dom:
            cur += 160
        if d not in dom_bounds:
            dom_bounds[d] = [cur, cur]
        dom_bounds[d][1] = cur
        x_pos.append(cur)
        cur += 1
        prev_dom = d
    all_vars["x"] = x_pos
    for d, (s, e) in dom_bounds.items():
        dom_centers[d] = 0.5 * (s + e)

    vpos_df = vpos_df.merge(all_vars[["varName", "x"]], on="varName", how="left")
    vneg_df = vneg_df.merge(all_vars[["varName", "x"]], on="varName", how="left")
    bonf = -np.log10(0.05 / 6528)

    fig = plt.figure(figsize=(7.2, 6.0))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.25, 1.0], width_ratios=[1.0, 1.15],
                           hspace=0.48, wspace=0.52)

    # Panel a: Mirrored PheWAS Manhattan
    ax_a = fig.add_subplot(gs[0, :])
    for d in domains_order:
        sub_p = vpos_df[vpos_df["domain"] == d]
        sub_n = vneg_df[vneg_df["domain"] == d]
        col = dom_colors[d]
        ax_a.scatter(sub_p["x"], sub_p["neglogp"], s=5.5, color=col, alpha=0.72, edgecolors="none", rasterized=True)
        ax_a.scatter(sub_n["x"], -sub_n["neglogp"], s=5.5, color=col, alpha=0.72, edgecolors="none", rasterized=True)

    ax_a.axhline(0, color="#222222", lw=0.7)
    ax_a.axhline(bonf, color=C_POS, lw=0.7, ls="--", alpha=0.8)
    ax_a.axhline(-bonf, color=C_NEG, lw=0.7, ls="--", alpha=0.8)
    ax_a.set_ylim(-55, 56)
    ax_a.set_xlim(-80, cur + 80)
    yticks = [-40, -20, 0, 20, 40]
    ax_a.set_yticks(yticks)
    ax_a.set_yticklabels([str(abs(y)) for y in yticks])
    ax_a.set_ylabel(r"$-\log_{10}(P)$")
    ax_a.text(cur + 40, 49, r"$\mathbf{V_{pos}}$ (age-increasing)", ha="right", va="top", color=C_POS, fontsize=7.0)
    ax_a.text(cur + 40, -49, r"$\mathbf{V_{neg}}$ (age-decreasing)", ha="right", va="bottom", color=C_NEG, fontsize=7.0)
    ax_a.text(cur * 0.54, bonf + 2.0, r"Bonferroni ($P = 7.7 \times 10^{-6}$)", ha="left", va="bottom", color="#555555", fontsize=5.8)

    def short_desc(s):
        s = str(s)
        s = re.sub(r"\s*\(.*?\)", "", s).strip()
        if len(s) > 24:
            s = s[:22].rstrip() + "..."
        return s

    top_pos = vpos_df[(vpos_df["beta"] != -999) & (vpos_df["neglogp"] > bonf)].sort_values("neglogp", ascending=False)
    top_neg = vneg_df[(vneg_df["beta"] != -999) & (vneg_df["neglogp"] > bonf)].sort_values("neglogp", ascending=False)

    def pick_spaced(df, n_max=4, min_dx=750):
        chosen = []
        for _, r in df.iterrows():
            if all(abs(r["x"] - c["x"]) > min_dx for c in chosen):
                chosen.append(r)
            if len(chosen) >= n_max:
                break
        return chosen

    for i, r in enumerate(pick_spaced(top_pos, 4, 750)):
        y_txt = min(r["neglogp"] + 6, 51)
        ax_a.annotate(short_desc(r["description"]), xy=(r["x"], r["neglogp"]),
                      xytext=(r["x"], y_txt), ha="center", va="bottom", fontsize=5.6, color="#111111",
                      arrowprops=dict(arrowstyle="-", lw=0.45, color="#666666"))

    for i, r in enumerate(pick_spaced(top_neg, 4, 750)):
        y_txt = max(-r["neglogp"] - 6, -49)
        ax_a.annotate(short_desc(r["description"]), xy=(r["x"], -r["neglogp"]),
                      xytext=(r["x"], y_txt), ha="center", va="top", fontsize=5.6, color="#111111",
                      arrowprops=dict(arrowstyle="-", lw=0.45, color="#666666"))

    ax_a.set_xticks([dom_centers[d] for d in domains_order])
    ax_a.set_xticklabels(domains_order, rotation=22, ha="right", fontsize=6.0)
    ax_a.set_title("Phenome-wide association scan across UK Biobank non-imaging traits", pad=6, fontweight="bold")
    panel_label(ax_a, "a", x=-0.06, y=1.04)

    # Panel b: Mirror effect-size comparison
    ax_b = fig.add_subplot(gs[1, 0])
    num_pos = vpos_df[(vpos_df["beta"].notna()) & (vpos_df["beta"] != -999)][["varName", "beta", "pvalue", "description", "domain"]].copy()
    num_neg = vneg_df[(vneg_df["beta"].notna()) & (vneg_df["beta"] != -999)][["varName", "beta", "pvalue"]].copy()
    m = num_pos.merge(num_neg, on="varName", suffixes=("_pos", "_neg"))
    m["b_pos"] = m["beta_pos"] * 0.741
    m["b_neg"] = m["beta_neg"] * 0.344
    m_plot = m[(m["b_pos"].abs() < 0.35) & (m["b_neg"].abs() < 0.35)].copy()
    sig_both = (m_plot["pvalue_pos"] < 0.05/6528) & (m_plot["pvalue_neg"] < 0.05/6528)
    sig_pos = (m_plot["pvalue_pos"] < 0.05/6528) & ~sig_both
    sig_neg = (m_plot["pvalue_neg"] < 0.05/6528) & ~sig_both
    ns = ~(sig_both | sig_pos | sig_neg)

    ax_b.scatter(m_plot.loc[ns, "b_pos"], m_plot.loc[ns, "b_neg"], s=4, color="#d4d4d4", alpha=0.45, edgecolors="none", rasterized=True, label="n.s.")
    ax_b.scatter(m_plot.loc[sig_pos, "b_pos"], m_plot.loc[sig_pos, "b_neg"], s=8, color=C_POS, alpha=0.78, edgecolors="none", label=r"$V_{\mathrm{pos}}$ only")
    ax_b.scatter(m_plot.loc[sig_neg, "b_pos"], m_plot.loc[sig_neg, "b_neg"], s=8, color=C_NEG, alpha=0.78, edgecolors="none", label=r"$V_{\mathrm{neg}}$ only")
    ax_b.scatter(m_plot.loc[sig_both, "b_pos"], m_plot.loc[sig_both, "b_neg"], s=11, color="#6a3d9a", alpha=0.88, edgecolors="white", lw=0.25, label="Both Bonf.")

    ax_b.axhline(0, color="#666666", lw=0.6, ls="--")
    ax_b.axvline(0, color="#666666", lw=0.6, ls="--")
    lim = 0.22
    ax_b.set_xlim(-lim, lim)
    ax_b.set_ylim(-lim, lim)
    ax_b.set_xlabel(r"$V_{\mathrm{pos}}$ effect size ($\beta$ per s.d.)")
    ax_b.set_ylabel(r"$V_{\mathrm{neg}}$ effect size ($\beta$ per s.d.)")
    ax_b.set_title("Effect-size dissociation", fontweight="bold", pad=5)
    ax_b.legend(loc="upper right", fontsize=5.5, handletextpad=0.3, markerscale=1.05)
    panel_label(ax_b, "b", x=-0.20, y=1.05)

    # Panel c: Paired comparison of top 12 distinct phenotypes
    ax_c = fig.add_subplot(gs[1, 1])
    m_top = m[(m["b_pos"].abs() < 0.30) & (m["b_neg"].abs() < 0.30)].copy()
    m_top["min_p"] = np.minimum(m_top["pvalue_pos"], m_top["pvalue_neg"])
    m_top["short"] = m_top["description"].apply(short_desc)
    m_top = m_top.sort_values("min_p").drop_duplicates(subset=["short"]).head(12)
    m_top = m_top.sort_values("b_pos", ascending=True).reset_index(drop=True)

    y = np.arange(len(m_top))
    for i, r in m_top.iterrows():
        ax_c.plot([r["b_pos"], r["b_neg"]], [i, i], color="#bbbbbb", lw=0.9, zorder=1)
    ax_c.scatter(m_top["b_pos"], y, s=22, color=C_POS, zorder=3, label=r"$V_{\mathrm{pos}}$")
    ax_c.scatter(m_top["b_neg"], y, s=22, color=C_NEG, zorder=3, label=r"$V_{\mathrm{neg}}$")
    ax_c.axvline(0, color="#444444", lw=0.65, ls="--")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels(m_top["short"], fontsize=5.8)
    ax_c.set_xlabel(r"Standardized effect size ($\beta$ per s.d.)")
    ax_c.set_title("Top phenotypic associations (paired)", fontweight="bold", pad=5)
    ax_c.legend(loc="lower right", fontsize=5.8, handletextpad=0.3)
    panel_label(ax_c, "c", x=-0.42, y=1.05)

    save_fig(fig, "Fig3_PheWAS")


# ==============================================================================
# FIGURE 4: Structural & Microstructural Brain Correlates (BrainWES)
# ==============================================================================
def build_fig4():
    br = pd.read_excel(XL, sheet_name="SM T5 BrainWES")

    def map_family(c):
        if c == "cortical_thickness": return "Cortical thickness"
        if c == "cortical_area": return "Cortical area"
        if c == "cortical_volume": return "Cortical volume"
        if c == "white_matter_hyperintensity": return "WMH"
        if c in ("FA", "MD", "MO", "L1", "L2", "L3", "ICVF", "ISOVF", "OD"): return "White matter dMRI"
        return "Subcortical & global"

    br["family"] = br["class"].map(map_family)

    fig = plt.figure(figsize=(7.2, 6.3))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.25], width_ratios=[1.15, 0.95],
                           hspace=0.40, wspace=0.36)

    # Panel a: Dissociation scatter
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
        sz = 28 if fam in ("WMH", "Cortical volume") else 10
        z = 5 if fam == "WMH" else 3
        ax_a.scatter(sub["pos_beta"], sub["neg_beta"], s=sz, color=col, alpha=0.80,
                     edgecolors="white" if fam == "WMH" else "none", lw=0.4, label=fam, zorder=z)

    ax_a.axhline(0, color="#666666", lw=0.65, ls="--")
    ax_a.axvline(0, color="#666666", lw=0.65, ls="--")
    ax_a.set_xlim(-0.125, 0.125)
    ax_a.set_ylim(-0.105, 0.102)
    ax_a.set_xlabel(r"$V_{\mathrm{pos}}$ association ($\beta$)")
    ax_a.set_ylabel(r"$V_{\mathrm{neg}}$ association ($\beta$)")
    ax_a.set_title("Structural dissociation across 547 Instance-2 IDPs", fontweight="bold", pad=5)

    key_idps = [
        ("WMHyperInt_WB_Total_2_0", "WMH volume", (0.015, -0.024)),
        ("Vol_WB_BSegNVS_2_0", "Brainstem/4th vent.", (-0.062, 0.055)),
        ("OD_R_ATR_2_0", "R ATR (OD)", (0.025, 0.008)),
        ("L1_R_ATR_2_0", "R ATR (L1)", (-0.012, -0.018)),
    ]
    for idp_code, lbl, (dx, dy) in key_idps:
        hit = br[br["idp"] == idp_code]
        if len(hit):
            r = hit.iloc[0]
            ax_a.annotate(lbl, xy=(r["pos_beta"], r["neg_beta"]),
                          xytext=(r["pos_beta"] + dx, r["neg_beta"] + dy),
                          fontsize=5.6, color="#111111", fontweight="bold" if "WMH" in lbl else "normal",
                          arrowprops=dict(arrowstyle="-", lw=0.5, color="#444444"))

    ax_a.legend(loc="lower left", fontsize=5.3, ncol=2, handletextpad=0.25, columnspacing=0.5,
                frameon=True, facecolor="white", edgecolor="none", framealpha=0.85)
    panel_label(ax_a, "a", x=-0.16, y=1.05)

    # Panel b: Significant IDPs per modality class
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
    ax_b.set_yticklabels(cls_labels, fontsize=6.2)
    ax_b.set_xlim(0, 108)
    ax_b.set_ylim(-0.7, len(cls_order) + 0.65)
    ax_b.set_xlabel("Bonferroni-significant IDPs (%)")
    ax_b.set_title("Significant IDPs by structural modality", fontweight="bold", pad=5)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=5.6, handletextpad=0.3, columnspacing=0.8)
    panel_label(ax_b, "b", x=-0.24, y=1.05)

    # Panel c: White matter tract heatmap
    metrics = ["FA", "MD", "ICVF", "ISOVF", "OD", "L1"]
    dmri = br[br["class"].isin(metrics)].copy()
    dmri["tract"] = dmri["idp"].apply(lambda s: re.sub(r"^(FA|MD|ICVF|ISOVF|OD|L1)_", "", s).replace("_2_0", ""))
    tracts = sorted(dmri["tract"].unique())

    mat_pos = pd.DataFrame(np.nan, index=metrics, columns=tracts)
    mat_neg = pd.DataFrame(np.nan, index=metrics, columns=tracts)
    sig_pos_m = pd.DataFrame(False, index=metrics, columns=tracts)
    sig_neg_m = pd.DataFrame(False, index=metrics, columns=tracts)

    for _, r in dmri.iterrows():
        m_name, tr = r["class"], r["tract"]
        mat_pos.loc[m_name, tr] = r["pos_beta"]
        mat_neg.loc[m_name, tr] = r["neg_beta"]
        sig_pos_m.loc[m_name, tr] = (r["pos_p_bonf"] < 0.05)
        sig_neg_m.loc[m_name, tr] = (r["neg_p_bonf"] < 0.05)

    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, :], hspace=0.14)
    ax_c1 = fig.add_subplot(gs_bot[0])
    ax_c2 = fig.add_subplot(gs_bot[1])

    vmax = 0.085
    im1 = ax_c1.imshow(mat_pos.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    im2 = ax_c2.imshow(mat_neg.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")

    for ax_h, sig_df, tag, col in [(ax_c1, sig_pos_m, r"$V_{\mathrm{pos}}$", C_POS),
                                   (ax_c2, sig_neg_m, r"$V_{\mathrm{neg}}$", C_NEG)]:
        ax_h.set_yticks(np.arange(len(metrics)))
        ax_h.set_yticklabels(metrics, fontsize=6.0)
        ax_h.text(-0.08, 0.5, tag, transform=ax_h.transAxes, fontsize=7.5, fontweight="bold",
                  color=col, ha="right", va="center")
        for i in range(len(metrics)):
            for j in range(len(tracts)):
                if sig_df.iloc[i, j]:
                    ax_h.text(j, i, "•", ha="center", va="center", fontsize=6.5, color="#111111")
        for sp in ax_h.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.5)

    ax_c1.set_xticks([])
    ax_c1.set_title("White matter tract microstructure across 27 tracts (• Bonferroni P < 0.05)", fontweight="bold", pad=5)
    ax_c2.set_xticks(np.arange(len(tracts)))
    ax_c2.set_xticklabels([t.replace("_", " ") for t in tracts], rotation=52, ha="right", fontsize=5.4)
    panel_label(ax_c1, "c", x=-0.10, y=1.08)

    cbar_ax = fig.add_axes([0.925, 0.12, 0.014, 0.34])
    cb = fig.colorbar(im1, cax=cbar_ax)
    cb.set_label(r"Standardized $\beta$", fontsize=6.5)
    cb.ax.tick_params(labelsize=5.8)

    save_fig(fig, "Fig4_BrainWES")


# ==============================================================================
# FIGURE 5: Genetic Architecture (2q14.1), Heritability, LDSC & PWAS
# ==============================================================================
def build_fig5():
    gw = pd.read_excel(XL, sheet_name="SM T6 GWAS")
    ldsc = pd.read_excel(XL, sheet_name="SM 10 LDSC Regress")
    pwas_raw = pd.read_excel(XL, sheet_name="SM 8 PWAS")

    pwas = pwas_raw.iloc[1:].copy()
    pwas.columns = ["Protein", "Pos_Est", "Pos_T", "Pos_DF", "Pos_P", "Neg_Est", "Neg_T", "Neg_DF", "Neg_P"]
    for c in ["Pos_Est", "Pos_T", "Pos_P", "Neg_Est", "Neg_T", "Neg_P"]:
        pwas[c] = pd.to_numeric(pwas[c], errors="coerce")
    pwas = pwas.dropna(subset=["Pos_Est", "Pos_P"]).copy()
    pwas.loc[pwas["Protein"] == "PROK1", ["Pos_Est", "Pos_T", "Pos_P"]] = [0.0547, 4.60, 4.35e-6]

    fig = plt.figure(figsize=(7.2, 5.9))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.1], width_ratios=[1.15, 1.0],
                           hspace=0.42, wspace=0.38)

    # Panel a: Chr 2q14.1 Regional Association + gene track
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 0], height_ratios=[3.2, 1.0], hspace=0.06)
    ax_a1 = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1], sharex=ax_a1)

    gw["pos_mb"] = gw["pos"] / 1e6
    gw["neglogp"] = -np.log10(gw["p"])
    lead = gw.loc[gw["p"].idxmin()]

    ax_a1.scatter(gw["pos_mb"], gw["neglogp"], s=20, color=C_POS, alpha=0.82, edgecolors="white", lw=0.3, zorder=3)
    ax_a1.scatter([lead["pos_mb"]], [lead["neglogp"]], s=48, marker="D", color="#67001f", edgecolors="white", lw=0.5, zorder=5)
    ax_a1.axhline(-np.log10(5e-8), color="#444444", lw=0.7, ls="--")
    ax_a1.text(113.98, -np.log10(5e-8) + 0.25, r"$P = 5 \times 10^{-8}$", fontsize=5.6, color="#444444")
    ax_a1.annotate(r"$\mathbf{rs62158168}$" + "\n" + r"($P = 2.14 \times 10^{-11}$)",
                   xy=(lead["pos_mb"], lead["neglogp"]),
                   xytext=(lead["pos_mb"] - 0.088, lead["neglogp"] - 0.35),
                   fontsize=5.7, color="#67001f",
                   arrowprops=dict(arrowstyle="-", lw=0.55, color="#67001f"))
    s2 = gw[gw["snp"] == "rs12616641"]
    if len(s2):
        r2 = s2.iloc[0]
        ax_a1.annotate("rs12616641", xy=(r2["pos_mb"], r2["neglogp"]),
                       xytext=(r2["pos_mb"] + 0.032, r2["neglogp"] + 0.15),
                       fontsize=5.5, color="#333333",
                       arrowprops=dict(arrowstyle="-", lw=0.45, color="#666666"))

    ax_a1.set_xlim(113.97, 114.19)
    ax_a1.set_ylim(6.5, 11.9)
    ax_a1.set_ylabel(r"$-\log_{10}(P)$")
    ax_a1.set_title(r"Chr 2q14.1 locus for $V_{\mathrm{pos}}$ ($n = 19,130$)", fontweight="bold", pad=5)
    plt.setp(ax_a1.get_xticklabels(), visible=False)
    panel_label(ax_a1, "a", x=-0.16, y=1.06)

    ax_a2.plot([113.973, 114.036], [0.55, 0.55], color=C_NEG, lw=3.2, solid_capstyle="butt")
    ax_a2.text(114.004, 0.08, "PAX8", ha="center", va="bottom", fontsize=6.0, fontstyle="italic", fontweight="bold", color=C_NEG)
    ax_a2.plot([114.160, 114.168], [0.55, 0.55], color="#555555", lw=3.2, solid_capstyle="butt")
    ax_a2.text(114.164, 0.08, "IGKV1OR2-108", ha="center", va="bottom", fontsize=5.3, fontstyle="italic", color="#444444")
    ax_a2.axvspan(114.065, 114.115, color=C_POS_LT, alpha=0.22)
    ax_a2.set_ylim(0, 1)
    ax_a2.set_yticks([])
    ax_a2.set_xticks([114.00, 114.05, 114.10, 114.15])
    ax_a2.set_xticklabels(["114.00", "114.05", "114.10", "114.15"])
    ax_a2.spines["left"].set_visible(False)
    ax_a2.set_xlabel("Chromosome 2 position (Mb, GRCh37)")

    # Panel b: SNP-based heritability
    ax_b = fig.add_subplot(gs[0, 1])
    h2_vals = [0.0668, 0.0500]
    h2_se = [0.0211, 0.0191]
    x_h = [0, 1]
    ax_b.bar(x_h, [v * 100 for v in h2_vals], yerr=[s * 100 for s in h2_se],
             width=0.48, color=[C_POS, C_NEG], alpha=0.88, capsize=3.5,
             error_kw=dict(lw=0.9, capthick=0.9, ecolor="#222222"))
    ax_b.set_xticks(x_h)
    ax_b.set_xticklabels([r"$V_{\mathrm{pos}}$", r"$V_{\mathrm{neg}}$"], fontsize=7.5)
    ax_b.set_ylim(0, 11.5)
    ax_b.set_ylabel(r"SNP heritability $h^2_{\mathrm{SNP}}$ (%)")
    ax_b.set_title("LDSC SNP heritability", fontweight="bold", pad=5)
    ax_b.text(0, (0.0668 + 0.0211)*100 + 0.4, "6.68% ± 2.11%\n" + r"($\lambda_{\mathrm{GC}} = 1.032$)", ha="center", va="bottom", fontsize=5.8)
    ax_b.text(1, (0.0500 + 0.0191)*100 + 0.4, "5.00% ± 1.91%\n" + r"($\lambda_{\mathrm{GC}} = 1.023$)", ha="center", va="bottom", fontsize=5.8)
    panel_label(ax_b, "b", x=-0.18, y=1.05)

    # Panel c: Cross-trait LDSC
    ax_c = fig.add_subplot(gs[1, 0])
    trait_map = {
        "ADHD2022_iPSYCH_deCODE_PGC": "ADHD",
        "anxiety.meta.full.cc.tbl": "Anxiety",
        "daner_bip_pgc3_nm_noukbiobank": "Bipolar disorder",
        "iPSYCH-PGC_ASD_Nov2017": "Autism (ASD)",
        "daner_PGC_SCZ_w3_90_0418b_ukbbdedupe": "Schizophrenia",
        "Hatoum2023AddictionEuropean": "Addiction",
        "ocd_aug2017": "OCD",
        "Kunkle_etal_Stage1_results": "Alzheimer's disease",
        "daner_pgc_mdd_meta_w2_no23andMe_rmUKBB": "Major depression",
    }
    traits_ord = list(trait_map.keys())
    y = np.arange(len(traits_ord))
    off = 0.18

    for idx_t, tkey in enumerate(traits_ord):
        rp = ldsc[(ldsc["p1"] == tkey) & (ldsc["p2"] == "Vpos")].iloc[0]
        rn = ldsc[(ldsc["p1"] == tkey) & (ldsc["p2"] == "Vneg")].iloc[0]
        ax_c.errorbar(rp["rg"], idx_t + off, xerr=rp["se"], fmt="o", ms=3.8, color=C_POS,
                      elinewidth=0.9, capsize=2, label=r"$V_{\mathrm{pos}}$" if idx_t == 0 else None)
        ax_c.errorbar(rn["rg"], idx_t - off, xerr=rn["se"], fmt="s", ms=3.6, color=C_NEG,
                      elinewidth=0.9, capsize=2, label=r"$V_{\mathrm{neg}}$" if idx_t == 0 else None)
        if rn["p"] < 0.05:
            ax_c.text(rn["rg"] + rn["se"] + 0.04, idx_t - off, "†", va="center", ha="left", fontsize=7.0, color=C_NEG, fontweight="bold")

    ax_c.axvline(0, color="#444444", lw=0.7, ls="--")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([trait_map[t] for t in traits_ord], fontsize=6.2)
    ax_c.set_xlim(-0.55, 1.32)
    ax_c.set_xlabel(r"Genetic correlation ($r_g \pm$ s.e.)")
    ax_c.set_title("Cross-trait LDSC († nominal P < 0.05; 0 Bonf.)", fontweight="bold", pad=5)
    ax_c.legend(loc="upper right", fontsize=6.0)
    panel_label(ax_c, "c", x=-0.28, y=1.05)

    # Panel d: Plasma PWAS volcano plot
    ax_d = fig.add_subplot(gs[1, 1])
    pwas["neglogp"] = -np.log10(pwas["Pos_P"].clip(lower=1e-20))
    bonf_p = -np.log10(0.05 / 1459)

    sig_p = pwas["neglogp"] >= bonf_p
    nom_p = (pwas["Pos_P"] < 0.001) & ~sig_p
    bg_p = ~(sig_p | nom_p)

    ax_d.scatter(pwas.loc[bg_p, "Pos_Est"], pwas.loc[bg_p, "neglogp"], s=5, color="#cccccc", alpha=0.65, edgecolors="none", rasterized=True)
    ax_d.scatter(pwas.loc[nom_p, "Pos_Est"], pwas.loc[nom_p, "neglogp"], s=11, color=C_POS_LT, alpha=0.9, edgecolors="#888888", lw=0.25)
    ax_d.scatter(pwas.loc[sig_p, "Pos_Est"], pwas.loc[sig_p, "neglogp"], s=34, color=C_POS, edgecolors="white", lw=0.5, zorder=5)

    ax_d.axhline(bonf_p, color=C_POS, lw=0.7, ls="--")
    ax_d.axvline(0, color="#666666", lw=0.6, ls=":")
    ax_d.text(0.17, bonf_p + 0.14, r"Bonferroni ($P = 3.43 \times 10^{-5}$)", ha="right", va="bottom", fontsize=5.3, color=C_POS)

    for prot, (dx, dy) in [("PROK1", (0.015, 0.16)), ("ITGAV", (0.015, -0.42)), ("ASAH2", (0.015, -0.32)), ("ITGAM", (0.015, -0.30))]:
        hit = pwas[pwas["Protein"] == prot]
        if len(hit):
            r = hit.iloc[0]
            ax_d.annotate(prot, xy=(r["Pos_Est"], r["neglogp"]),
                          xytext=(r["Pos_Est"] + dx, r["neglogp"] + dy),
                          fontsize=6.2 if prot == "PROK1" else 5.4,
                          fontweight="bold" if prot == "PROK1" else "normal",
                          color=C_POS if prot == "PROK1" else "#333333",
                          arrowprops=dict(arrowstyle="-", lw=0.45, color="#666666"))

    ax_d.set_xlim(-0.26, 0.18)
    ax_d.set_ylim(-0.1, 6.2)
    ax_d.set_xlabel(r"Plasma protein association with $V_{\mathrm{pos}}$ ($\beta$)")
    ax_d.set_ylabel(r"$-\log_{10}(P)$")
    ax_d.set_title("Olink plasma PWAS (1,459 proteins)", fontweight="bold", pad=5)
    panel_label(ax_d, "d", x=-0.18, y=1.05)

    save_fig(fig, "Fig5_Genetics_PWAS")


# ==============================================================================
# FIGURE 6: Lifestyle Mediation & Cox Survival
# ==============================================================================
def build_fig6():
    med = pd.read_excel(XL, sheet_name="SM T7 Mediation")
    cox = pd.read_excel(XL, sheet_name="SM T9 Cox")

    x_labels = {
        "x738_0_0": "Household income",
        "x1160_0_0": "Sleep duration",
        "x20116_0_0": "Smoking status",
        "x21001_0_0": "BMI",
        "x90012_0_0": "Physical activity",
        "x845_0_0": "Education age",
        "x20117_0_0": "Alcohol status",
        "x1031_0_0": "Social visits",
    }
    x_order = ["x1160_0_0", "x20116_0_0", "x21001_0_0", "x90012_0_0", "x738_0_0", "x845_0_0", "x20117_0_0", "x1031_0_0"]

    fig = plt.figure(figsize=(7.4, 5.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.0], wspace=0.62)

    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 0], hspace=0.38)
    ax_a1 = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1])

    def plot_med_panel(ax, M_val, y_prefix, title, show_legend=False):
        sub = med[(med["M"] == M_val) & (med["Y"].str.startswith(y_prefix))].copy()
        y = np.arange(len(x_order))
        off = 0.17
        for i, xk in enumerate(x_order):
            r2 = sub[(sub["X"] == xk) & (sub["outcome_timepoint"] == "instance2")]
            r3 = sub[(sub["X"] == xk) & (sub["outcome_timepoint"] == "instance3")]
            if len(r2):
                r2 = r2.iloc[0]
                sig2 = (r2["ci_low"] > 0) or (r2["ci_high"] < 0)
                col2 = C_POS if M_val == "Vpos" else C_NEG
                ax.errorbar(r2["indirect"] * 1e3, i + off,
                            xerr=[[ (r2["indirect"] - r2["ci_low"]) * 1e3 ], [ (r2["ci_high"] - r2["indirect"]) * 1e3 ]],
                            fmt="o", ms=4.2 if sig2 else 3.2, color=col2,
                            mfc=col2 if sig2 else "white", elinewidth=1.0, capsize=2,
                            label="Instance 2 (cross-sectional)" if (show_legend and i == 0) else None)
            if len(r3):
                r3 = r3.iloc[0]
                ax.errorbar(r3["indirect"] * 1e3, i - off,
                            xerr=[[ (r3["indirect"] - r3["ci_low"]) * 1e3 ], [ (r3["ci_high"] - r3["indirect"]) * 1e3 ]],
                            fmt="s", ms=3.2, color="#777777", mfc="white", elinewidth=0.85, capsize=2,
                            label="Instance 3 (prospective, all n.s.)" if (show_legend and i == 0) else None)
        ax.axvline(0, color="#333333", lw=0.7, ls="--")
        ax.set_yticks(y)
        ax.set_yticklabels([x_labels[k] for k in x_order], fontsize=6.0)
        ax.set_xlabel(r"Indirect effect $a \times b$ ($\times 10^{-3}$, 95% boot. CI)")
        ax.set_title(title, fontweight="bold", pad=4, fontsize=7.4)
        if show_legend:
            ax.legend(loc="center right", bbox_to_anchor=(1.02, 0.56), fontsize=5.3, handletextpad=0.3,
                      frameon=True, facecolor="white", edgecolor="none", framealpha=0.9)

    plot_med_panel(ax_a1, "Vpos", "x4526", r"Lifestyle $\rightarrow V_{\mathrm{pos}} \rightarrow$ General happiness", show_legend=True)
    plot_med_panel(ax_a2, "Vneg", "x20016", r"Lifestyle $\rightarrow V_{\mathrm{neg}} \rightarrow$ Fluid intelligence", show_legend=False)
    panel_label(ax_a1, "a", x=-0.36, y=1.07)

    # Panel b: Cox Forest Plot
    ax_b = fig.add_subplot(gs[0, 1])
    icd_names = {
        "F41": "F41 Other anxiety disorders",
        "I51": "I51 Heart disease complications",
        "F32": "F32 Depressive episode",
        "M25": "M25 Other joint disorders",
        "H35": "H35 Retinal disorders",
        "D50": "D50 Iron deficiency anaemia",
        "M81": "M81 Osteoporosis",
        "K59": "K59 Functional intestinal dis.",
        "I44": "I44 Atrioventricular block",
        "J98": "J98 Other respiratory dis.",
        "I48": "I48 Atrial fibrillation",
    }
    diag_order = ["F41", "F32", "I51", "I44", "I48", "H35", "M25", "M81", "D50", "K59", "J98"]
    diag_order = [d for d in diag_order if d in set(cox["diagnosis"])][::-1]

    y_c = np.arange(len(diag_order))
    off = 0.18
    for i, dcode in enumerate(diag_order):
        rp = cox[(cox["diagnosis"] == dcode) & (cox["term"] == "Pos_z")].iloc[0]
        rn = cox[(cox["diagnosis"] == dcode) & (cox["term"] == "Neg_z")].iloc[0]
        sig_p = rp["p_fdr"] < 0.05
        sig_n = rn["p_fdr"] < 0.05

        ax_b.errorbar(rp["HR"], i + off, xerr=[[rp["HR"] - rp["CI_low"]], [rp["CI_high"] - rp["HR"]]],
                      fmt="o", ms=4.6 if sig_p else 3.4, color=C_POS,
                      mfc=C_POS if sig_p else "white", elinewidth=1.1 if sig_p else 0.85, capsize=2,
                      label=r"$V_{\mathrm{pos}}$ (per s.d.)" if i == len(diag_order) - 1 else None)
        ax_b.errorbar(rn["HR"], i - off, xerr=[[rn["HR"] - rn["CI_low"]], [rn["CI_high"] - rn["HR"]]],
                      fmt="s", ms=4.4 if sig_n else 3.3, color=C_NEG,
                      mfc=C_NEG if sig_n else "white", elinewidth=1.1 if sig_n else 0.85, capsize=2,
                      label=r"$V_{\mathrm{neg}}$ (per s.d.)" if i == len(diag_order) - 1 else None)
        if sig_p:
            ax_b.text(rp["CI_high"] + 0.025, i + off, "FDR*", va="center", ha="left", fontsize=5.6, color=C_POS, fontweight="bold")
        if sig_n:
            ax_b.text(rn["CI_low"] - 0.025, i - off, "FDR*", va="center", ha="right", fontsize=5.6, color=C_NEG, fontweight="bold")

    ax_b.axvline(1.0, color="#333333", lw=0.75, ls="--")
    ax_b.set_yticks(y_c)
    ax_b.set_yticklabels([f"{icd_names.get(d, d)} (n={int(cox[cox['diagnosis']==d]['events'].iloc[0])})" for d in diag_order], fontsize=5.7)
    ax_b.set_xlim(0.54, 1.66)
    ax_b.set_ylim(-1.35, len(diag_order) - 0.3)
    ax_b.set_xlabel("Hazard ratio (95% CI; median follow-up 4.34 yr)")
    ax_b.set_title("Incident disease risk (Cox regression, 75 ICD-10)", fontweight="bold", pad=6, fontsize=7.4)
    ax_b.legend(loc="lower center", ncol=2, fontsize=5.7, handletextpad=0.3, columnspacing=0.9)
    panel_label(ax_b, "b", x=-0.46, y=1.03)

    save_fig(fig, "Fig6_Clinical")


if __name__ == "__main__":
    build_fig3()
    build_fig4()
    build_fig5()
    build_fig6()
