# Expected values — use these to check a re-run

Numbers below were computed from the files currently on the cluster on 2026-12-12
(not from the manuscript). If a re-run reproduces them within rounding, the
pipeline is wired up correctly.

## Sample

| Quantity | Value | Where |
| :--- | :--- | :--- |
| Participants with computed variability | **40,223** | `ukb_glasser_variability_2_0.mat` → `fMRI_Glasser_eID_2_0` |
| Excluded for FD > 0.2 mm | **3,362** | `BrainMRICov.HeadMotion_2_0` |
| Analytic sample | **36,861** | `Y360p_PosNeg.txt` rows |
| Women / men | **20,035 / 16,826** | `Sex_0_0` (0 = female) |
| Age | **63.78 ± 7.67** (44–82) | `AgeAttend_2_0` |
| Mean FD | **0.110 ± 0.036** | `HeadMotion_2_0` |
| Ethnicity (White/Black/Asian/Other) | **35,653 / 169 / 378 / 227** (+434 unclassified) | `Race_1..4` |

## Vpos / Vneg

| Quantity | Value |
| :--- | :--- |
| Vpos mean ± SD | 0.672 ± 0.069 (range 0.238–0.952) |
| Vneg mean ± SD | 0.618 ± 0.057 (range 0.205–0.908) |
| r(Vpos, Vneg) | **0.5735** raw; 0.4827 after the archived z-transform |

## Genetics

| Quantity | Value | Note |
| :--- | :--- | :--- |
| Variants in the merged GWAS | **8,608,580** | one PLINK2 run over chr1–22 |
| Covariate-complete N (gene file) | **25,927** | `UKB_GeneCov_MRI.txt` |
| β / t / P for `rs12616641` (2024-10 run) | 0.0772 / 9.87 / **6.09e-23** | see `FUMA_Results/merged_gwas_results_Pos.gz` |
| β / t / P for `rs12616641` (2025-01 run, with TDI) | 0.0917 / 7.84 / **4.87e-15** | `GWAS/GWAS.Pos.glm.linear` |
| SNPs with P<5e-8 (2024 run) | 39 | all at 2q14.1 |
| SNP h² Vpos / Vneg | 0.0668 (0.0211) / 0.0500 (0.0191) | SM 9 |
| LDSC intercept Vpos / Vneg | 1.0061 / 1.0031 | SM 9 |
| Genetic correlation, Vpos × AD | rg = **−0.1802**, se 0.1462, P = **0.2176** | SM 10 |
| Genetic correlation, Vneg × anxiety | rg = 0.7757, se 0.3687, P = 0.0354 | nominal only |

The step-07 re-run is expected to land near the 2024 numbers (N ≈ 24,800),
because it drops TDI from the covariate list. If it lands near 14,756 instead,
the covariate file still contains a sparse column — check `gwas_qc.txt`.

## Proteomics

| Quantity | Value |
| :--- | :--- |
| Protein assays in the file | 2,920 |
| Assays with ≥90 % coverage in the imaging subsample | **1,460** |
| Proteins actually tested (SM 8) | **1,459** |
| Bonferroni threshold | 0.05/1,459 = **3.43e-5** |
| PROK1 (Vpos) | β = 0.0627, t = 4.24, df = 4,539, **P = 2.24e-5** → survives |
| Under 0.05/2,920 = 1.71e-5 | PROK1 would **not** survive |

## Figure 2f (18 maps with P_spin < 0.05)

| Map | r | P_spin |
| :--- | ---: | ---: |
| VAChT (FEOBV) | +0.538 | 2e-4 |
| FC homology | +0.476 | 9e-4 |
| Gradient 04 | +0.438 | 1.7e-3 |
| Cognition PC1 | +0.288 | 0.021 |
| Gradient 03 | −0.246 | 0.047 |
| CMRglc | −0.388 | 6e-3 |
| Inter-subject variability | −0.413 | 0.010 |
| S–A axis | −0.453 | 2e-4 |
| Evolutionary expansion | −0.480 | 1e-4 |
| Gradient 01 | −0.631 | 2e-4 |

(full list: `revision/fig2f_data.csv`)

## PheWAS sign checks

| Trait | Vpos | Vneg |
| :--- | :--- | :--- |
| Leg fat percentage (right) | β = +0.030, P = 1.2e-24 | β = −0.003, P = 0.31 |
| Leg fat-free mass (right) | β = +0.028, P = 1.6e-18 | β = +0.0115, P = 3.4e-4 |
| White matter hyperintensities | β = +0.003, P = 0.52 | β = **−0.016, P = 5.4e-4** |
| IGF-1 (baseline only) | β = −0.0071, P = 0.19 | β = −0.0031, P = 0.56 |
| HbA1c (baseline only) | β = +0.0067, P = 0.21 | β = −0.015, P = 0.005 |
