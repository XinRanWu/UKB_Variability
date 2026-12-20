# UKB_Variability

Analysis and visualization code for:

> **Aging Reshapes Brain Variability Gradients and Their Cognitive-Health Implications in 36,861 Adults**
>
> Zeyu Cheng\*, Jie Zhang\*, Zhaowen Liu\*, Zhengxu Lian, Songjun Peng, Ruohan Zhang, Nanyu Kuang, Yu Liu, Jianfeng Feng, Xinran Wu†

---
DOI: 10.64898/2026.12.18.775136 (BioRXiv)
---

## Overview

This repository provides the full statistical analysis pipelines and figure-generation scripts used to characterize age-related changes in regional resting-state functional connectivity (FC) temporal variability across **36,861 UK Biobank adults** (aged 44–82 years; Glasser 360 cortical parcellation) and link age-increasing sensorimotor variability (**$V_{\text{pos}}$**, 193 parcels) and age-decreasing association-cortex variability (**$V_{\text{neg}}$**, 75 parcels) to:

1. **Cortical topography & multi-scale neurobiological decoding** (Neurosynth, Yeo-7 networks, neuromaps 10,000-rotation spin tests; **Fig. 2**)
2. **Phenome-wide behavioral and clinical associations** (7,888 non-imaging, non-assay PHESANT outcomes across 11 domains; Bonferroni $P < 6.34 \times 10^{-6}$; **Fig. 3**)
3. **Brain-wide structural and microstructural MRI correlates** (547 Instance-2 T1-weighted and dMRI/NODDI IDPs; **Fig. 4**)
4. **Genetic architecture and Olink plasma proteomics** (GWAS across 8,605,439 variants in $n = 19,130$ British-ancestry participants; LDSC $h^2_{\text{SNP}}$; 1,459 plasma proteins; **Fig. 5**)
5. **Targeted blood and metabolic biomarkers** (136 numeric UKB Category 717 markers × 2 scores = 272 tests; within-family Bonferroni FWE $P < 1.84 \times 10^{-4}$; **Fig. 6**)
6. **Exploratory lifestyle mediation and prospective clinical survival analysis** (5,000-resample bootstrap mediation; Cox proportional hazards across 75 incident ICD-10 diagnoses over median 4.34-year follow-up; **Fig. 7**)
7. **Robustness and sensitivity analyses** (Schaefer 100/200/400 parcellations, global signal regression boundary condition, split-half replication, socioeconomic adjustment, and quadratic age; **Figs. S1–S6**)

---

## Repository Structure

```text
UKB_Variability/
├── analysis/                                     # Primary statistical & neuroimaging pipelines
│   ├── UKB_variability_all.m                     # MATLAB: regional variability, age LMM (360 parcels), BrainWES (547 IDPs), GWAS prep, PWAS (1,459 proteins)
│   ├── UKB_variability_all.R                     # R: bootstrap lifestyle mediation & prospective Cox proportional hazards models
│   ├── UKB_variability_all.sh                    # Bash: PHESANT PheWAS, PLINK 2.0 GWAS array & merge, LDSC SNP-heritability
│   ├── UKB_variability_biomarker.m               # MATLAB: targeted Category 717 blood & metabolic biomarker LMMs
│   ├── UKB_variability_decode.py                 # Python: neuromaps 10,000-rotation spin-permutation decoding
│   ├── UKB_variability_gwas_plots.R              # R: genome-wide Manhattan & QQ plots (Fig. 5a,b; Fig. S5)
│   ├── UKB_variability_sensitivity_parcellation.m # MATLAB: Glasser 360 vs. Schaefer 100/200/400 sensitivity (Figs. S1–S2)
│   ├── UKB_variability_sensitivity_gsr.m         # MATLAB: global signal regression (GSR) boundary check (Fig. S3)
│   └── UKB_variability_sensitivity_spec.m        # MATLAB: split-half, education/TDI SES adjustment, and quadratic age^2 (Fig. S4)
├── figures/                                      # Publication-grade figure generation scripts (Python / R)
│   ├── plot_fig2_spatial_aging.py                # Fig. 2: pure-vector ggseg Glasser-360 maps, Neurosynth cloud, Yeo-7 radar, neuromaps bars
│   ├── plot_fig3_phewas.py                       # Fig. 3: 11-domain mirrored PheWAS Manhattan, exact signed-Z specificity, |beta| ridgeline
│   ├── plot_fig4_brainwes.py                     # Fig. 4: 547-IDP dissociation, ggseg cortical/subcortical maps, 27-tract NODDI heatmap
│   ├── render_fig4c_brain.R                      # R: ggseg Desikan–Killiany & FreeSurfer aseg polygon exporter for Fig. 4c
│   ├── plot_fig5_genetics_pwas.py                # Fig. 5: genome-wide Manhattan plots, Chr 2q14.1 LocusZoom, Olink PWAS volcano
│   ├── plot_fig6_biomarkers.py                   # Fig. 6: targeted blood & metabolic biomarker FWE volcano plots
│   ├── plot_fig7_clinical.py                     # Fig. 7: bootstrap lifestyle mediation & prospective Cox survival forest plots
│   ├── plot_supp_figures.py                      # Supplementary Figs. S2–S6
│   └── plot_graphical_abstract.py                # Conceptual bidirectional aging schematic (Graphical Abstract)
├── docs/                                         # Pipeline notes & reproducibility reference values
│   ├── CHANGES_vs_legacy.md
│   └── expected_values.md
├── LICENSE
└── README.md
```

---

## Requirements

- **MATLAB** (R2018b or newer) with Statistics and Machine Learning Toolbox
- **R** (≥ 4.2) with `data.table`, `lmerTest`, `survival`, `PHESANT`, `ggseg`, `ggplot2`
- **Python** (≥ 3.9) with `numpy`, `pandas`, `matplotlib`, `Pillow`, `openpyxl` (and `neuromaps`, `nilearn`, `nibabel` for spin-test recomputation)
- **CLI tools**: `PLINK 2.0` (`v2.00a6LM`), `LDSC` (`v1.0.1`)

---

## Data Availability & Ethics

Individual-level neuroimaging, genetic, biomarker, and clinical data from the UK Biobank are not included in this repository in accordance with UK Biobank data-sharing policies. Data were accessed under approved UK Biobank application **19542** with ethical approval from the North West Multi-centre Research Ethics Committee (**11/NW/0382**). Qualified researchers can apply for access at [https://www.ukbiobank.ac.uk/enable-your-research](https://www.ukbiobank.ac.uk/enable-your-research).

---

## License

This code is released under the MIT License (see [LICENSE](LICENSE)).
