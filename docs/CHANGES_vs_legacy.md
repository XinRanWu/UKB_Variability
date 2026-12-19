# What changed relative to the original scripts

Every entry lists the legacy source, the replacement, and the reason. The legacy
code is kept read-only on the cluster; nothing here overwrites it.

| # | Legacy source | Replacement | Change | Why |
| :--- | :--- | :--- | :--- | :--- |
| 1 | `project/Variability_Aging/UKB_variablity_glasser.m` (1,132 lines: variability + phenotypes + LMM + plotting + exports) | `01_compute_variability.m`, `02_qc_define_vpos_vneg.m`, `06_brain_structure.m` | Split into three scripts; all paths moved to `config/config.m`; every intermediate written to disk | A single file that reuses variable names (`VroiTAge` is assigned four times for four different models) makes it impossible to know which model produced the published mask |
| 2 | line 187: `Y360p_roi(Y360p_roi.HeadMotion_2_0>0.2,:) = []` | `02_qc_define_vpos_vneg.m` §2 | Same rule, but the count is written to `qc_funnel.csv` and the resulting N is asserted | The manuscript quoted five different sample sizes |
| 3 | lines 389-500: four different age models assigned to the same variables; `MaskPos/MaskNeg` built from whichever ran last | `02_qc_define_vpos_vneg.m` §3 | **One** documented model: `y ~ Age + Sex + Race + HeadMotion + TIV + (1|Centre)`, matching the Methods | The published mask cannot be traced to a specific model |
| 4 | `code/UKB_GWAS.m` (SFC template) | `05_genetics/07_gwas.m` + `07_gwas.slurm` | Same PLINK2 design; position-based column selection replaced by name-based; N and lambda GC reported | The template's `UKB_BrainMRICov(:,[1,14])` assumes a column order that has since changed |
| 5 | `GWAS/` run of 2025-01-05 (`GWAS.log`) | `05_genetics/07_gwas.m` | **Covariates: `TDI_0_0` removed**, `SNR_2_0` kept; adds `AgeAttend_2_0_c2` | With TDI the analysed N fell to 14,756 and the lead SNP dropped from P=6.1e-23 to P=4.9e-15; the manuscript's numbers come from the pre-TDI run |
| 6 | `code/UKB_VariabilityStatistics.R` lines 399-463; `UKB_variablity_glasser_SEM.R` lines 274-388 (Cox) | `08_clinical/13_cox.R` | **Bug fix:** `SurvStatus <- as.integer(SurvTime == 0)` → event = first occurrence after imaging. **Bug fix:** exposure `PC1` → `Pos` and `Neg`. Adds `cox.zph`, median follow-up, events/N, centre as stratum | As written, the legacy model had almost no events and did not test Vpos/Vneg |
| 7 | `PHESANT/UKB_Mediate_0_to_2.csv`, `UKB_Mediate_0_to_3.csv` | `08_clinical/12_mediation.R` | Enforces X(0) → M(2) → Y(3); 5,000-draw bootstrap percentile CI; reports proportion mediated | The archived files use Y at the same visit as M, and the 0_to_3 file has X and Y swapped |
| 8 | `code/run_bootstrap_Mediation.R` (848 lines, generic) | `08_clinical/12_mediation.R` | Same estimator, reduced to a closed-form OLS + weighted-bootstrap implementation (≈3 s per model instead of minutes) | Needed to make 90 models × 5,000 draws feasible |
| 9 | `pheWES_VPosNeg.slurm` with `--confounderfile UKB_rfmri_confounder_instance_2.csv` | `03_phewas/04_phewas.sh` | Confounder file rebuilt and documented: age(0), age(2), sex, centre, mean FD, SNR | The manuscript described two other covariate sets, neither of which was what the code used |
| 10 | `PHESANT/UKB_VPos.csv` (z-scored, SD 0.741, undocumented transform) | `02_qc_define_vpos_vneg.m` §4 | Exposure = z-score of the raw Vpos/Vneg; PHESANT applies the covariates | Double adjustment (residualised exposure + covariate file) is not reproducible from the archived file |
| 11 | PWAS: no script archived | `06_proteomics/10_pwas.R` | Explicit filter: proteins with ≥90 % coverage in the imaging subsample (1,458 of 2,920); Bonferroni `0.05/1458` | The Methods claimed 2,920 proteins were tested, which changes whether PROK1 survives correction |
| 12 | `ukb_variability_neuromaps_age_effect2.xlsx` + hand-assembled Figure 2F | `07_decoding/11_neuromaps.py` | Labels bound to their own r value; plot regenerated from the CSV | The legacy figure bound labels to ranked bar positions: 11 of 14 bars were wrong |
| 13 | `ADNI3_variablity_glasser*.m` (three unfinished variants) | `08_clinical/14_adni_validation.m` | One script: variability → group LMM → SM T10/T11 | No ADNI result table was ever written to disk |
| 14 | APOE4 / AD-genotype block in `code/UKB_GWAS.m` | `05_genetics/15_apoe_ad_prs.m` | Re-pointed at Vpos/Vneg; adds AD PRS and dementia status; stratified at 65 | The Abstract claimed an AD genetic-risk association that had never been tested |
| 15 | `code/UKB_MendelianRandomization.R` | `09_optional_mr/16_mr.R` | Kept as a **stub** that refuses to run with <3 instruments | Vpos has one locus, Vneg has none — MR is not identifiable (see header) |

## Known gaps

* **Helper functions live in `WU_LabsTools`.** `func_arch_var.m`,
  `LMM_withFormula2.m`, `idFinderNum/Cell.m` are in
  `DataAnalysis/wxr_toolbox/toolbox_matlab/WU_LabsTools`, not in `ZJLab_Toolset`.
  `config/config.m` adds that folder (`CFG.tool4`); without it step 01 fails with
  "undefined function func_arch_var".
* **ADNI demographics.** `ADNI3_Subject_info` (age, sex, race, handedness) is not
  written by any script and was an existing workspace variable. Candidate sources:
  `~/ADNI_Project/data/tabular_data/original/ADNI3_with_PET_9_03_2024.csv`
  and `ADNI3_fMRI_ts.mat` (`ADNI3_fMRI_subinfo`). Step 14 therefore runs
  unadjusted unless `CFG.adni_demo` is set.

## Reproducibility notes

* Random seeds: `CFG.seed = 123` (MATLAB) and `set.seed(CFG$seed)` (R). The spin
  test uses `n_perm = 10000, seed = 123`.
* All scripts are idempotent: re-running overwrites their own outputs only.
* `results_pipeline/` mirrors the manuscript's figure/table numbering, so a
  reviewer can be pointed at one folder per display item.
