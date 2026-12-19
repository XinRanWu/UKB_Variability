#!/usr/bin/env python3
"""
UKB_variability_decode.py
=========================
Section P1 (+P2): neuromaps decoding of the ageing variability map, and the
rebuilt Figure 2f.

This is the only Python step in the pipeline. Run it on a compute node with

    module load miniconda3          # the login node has no python3
    pip install neuromaps nilearn nibabel pandas matplotlib

Two independent entry points:

    python UKB_variability_decode.py compute   # spin tests against neuromaps
    python UKB_variability_decode.py plot      # Figure 2f from the results table

`compute` writes  results_pipeline/decoding/neuromaps_results.csv
    columns: source, desc, correlation, p
which is exactly the table the manuscript figure is built from.

`plot` needs only pandas + matplotlib and binds every label to its own r value.
The legacy figure bound labels to ranked bar positions, which put 11 of the 14
bars on the wrong row (e.g. inter-subject variability plotted at +0.54 while the
data give -0.413).

PATH OVERRIDES: set UKB_ROOT / UKB_PROJ / UKB_RES, same as the other scripts.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def cfg():
    root = Path(os.environ.get("UKB_ROOT", "/public/home/zhangjie/ZJLab/UKBiobank_Project"))
    proj = Path(os.environ.get("UKB_PROJ", root / "project" / "Variability_Aging"))
    res = Path(os.environ.get("UKB_RES", proj / "results_pipeline"))
    return proj, res


# --------------------------------------------------------------------- P1a
def compute(n_perm: int = 10000, seed: int = 123) -> int:
    """Spin-test the ageing t-map against every annotation in the registry."""
    try:
        from neuromaps import datasets, transforms, stats
        from neuromaps.parcellate import Parcellater
    except ImportError:
        sys.exit("need: pip install neuromaps nilearn nibabel")

    _, res = cfg()
    outdir = res / "decoding"
    outdir.mkdir(parents=True, exist_ok=True)

    age = pd.read_csv(res / "phenotypes" / "age_effect_360.csv")
    tmap = age.sort_values("region")["t"].to_numpy()
    assert tmap.size == 360, f"expected 360 parcels, got {tmap.size}"

    parc = Parcellater("glasser360", "fsLR", density="32k")
    tmap_surf = parc.fit_transform(tmap, "fsLR", "32k")

    rows = []
    for name, (src, desc) in REGISTRY.items():
        try:
            ann = datasets.fetch_annotation(source=src, desc=desc)
            if ann.shape != tmap_surf.shape:
                ann = transforms.resample(ann, tmap_surf, "fsLR", "32k")[0]
            r, p = stats.compare_images(tmap_surf, ann, nulls="spin",
                                        n_perm=n_perm, seed=seed)
        except Exception as exc:                       # noqa: BLE001
            print(f"[skip] {name}: {exc}")
            continue
        rows.append(dict(source=src, desc=desc, correlation=float(r), p=float(p)))
        print(f"{name:28s} r={r:+.3f}  p_spin={p:.4f}")

    df = pd.DataFrame(rows).sort_values("correlation", ascending=False)
    df.to_csv(outdir / "neuromaps_results.csv", index=False)
    print(f"wrote {outdir/'neuromaps_results.csv'}  ({len(df)} maps)")
    return 0


REGISTRY = {
    f"{s}|{d}": (s, d) for s, d in [
        ("tuominen", "feobv"), ("aghourian2017", "feobv"), ("bedard2019", "feobv"),
        ("beliveau2017", "dasb"), ("savli2012", "dasb"), ("dukart2018", "fpcit"),
        ("savli2012", "p943"), ("margulies2016", "fcgradient01"),
        ("margulies2016", "fcgradient03"), ("margulies2016", "fcgradient04"),
        ("margulies2016", "fcgradient10"), ("xu2020", "evoexp"),
        ("xu2020", "FChomology"), ("sydnor2021", "SAaxis"),
        ("mueller2013", "intersubjvar"), ("raichle", "cmrglc"),
        ("laurikainen2018", "fmpepd2"), ("neurosynth", "cogpc1"),
    ]
}

PRETTY = {
    "tuominen|feobv": "VAChT (FEOBV)",
    "xu2020|FChomology": "FC homology",
    "margulies2016|fcgradient04": "Gradient 04",
    "aghourian2017|feobv": "VAChT (FEOBV, Aghourian)",
    "beliveau2017|dasb": "5-HTT (DASB)",
    "bedard2019|feobv": "VAChT (FEOBV, Bedard)",
    "savli2012|dasb": "5-HTT (DASB, Savli)",
    "dukart2018|fpcit": "DAT (FP-CIT)",
    "neurosynth|cogpc1": "Cognition PC1",
    "margulies2016|fcgradient03": "Gradient 03",
    "savli2012|p943": "P943 (5-HT1B)",
    "margulies2016|fcgradient10": "Gradient 10",
    "laurikainen2018|fmpepd2": "FMP-EPD2 (D2/3)",
    "raichle|cmrglc": "CMRglc",
    "mueller2013|intersubjvar": "Inter-subject variability",
    "sydnor2021|SAaxis": "S-A axis",
    "xu2020|evoexp": "Evolutionary expansion",
    "margulies2016|fcgradient01": "Gradient 01",
}


# --------------------------------------------------------------------- P1b
def plot(csv_path: str | None = None, out: str | None = None) -> int:
    """Figure 2f from the results table (no internet, no neuromaps needed)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _, res = cfg()
    csv_path = csv_path or str(res / "decoding" / "neuromaps_results.csv")
    out = out or str(res / "decoding" / "Figure2F_rebuilt.pdf")

    df = pd.read_csv(csv_path)
    df["label"] = [PRETTY.get(f"{s}|{d}", f"{s} {d}")
                   for s, d in zip(df["source"], df["desc"])]
    df = df[df["p"] < 0.05].sort_values("correlation")

    def stars(p):
        return "***" if p < 0.001 else ("**" if p < 0.01 else "*")

    fig, ax = plt.subplots(figsize=(6.0, 5.0))
    y = np.arange(len(df))
    colors = ["#2166ac" if r < 0 else "#b2182b" for r in df["correlation"]]
    ax.barh(y, df["correlation"], color=colors, height=0.74, edgecolor="none", zorder=3)
    ax.axvline(0, color="k", lw=0.9, zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels(df["label"], fontsize=8)
    ax.set_xlim(-0.90, 0.78)
    ax.set_xlabel("Spatial correlation with the age effect on FC variability ($r$)", fontsize=8.5)
    ax.grid(axis="x", color="#e6e6e6", lw=0.6, zorder=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    for i, (r, p) in enumerate(zip(df["correlation"], df["p"])):
        ax.text(r + (0.015 if r > 0 else -0.015), i, f"{r:.2f}{stars(p)}",
                va="center", ha="left" if r > 0 else "right", fontsize=6.8)
    ax.text(-0.22, 1.03, "f", transform=ax.transAxes, fontsize=13, fontweight="bold",
            ha="left", va="bottom")
    fig.tight_layout()
    fig.savefig(out, dpi=600, bbox_inches="tight")
    fig.savefig(Path(out).with_suffix(".png"), dpi=600, bbox_inches="tight")
    print(f"wrote {out} and .png  ({len(df)} maps with P_spin < 0.05)")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=["compute", "plot"])
    ap.add_argument("--csv", default=None, help="results table for plot")
    ap.add_argument("--out", default=None, help="output path for plot")
    a = ap.parse_args()
    sys.exit(compute() if a.mode == "compute" else plot(a.csv, a.out))
