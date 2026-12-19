# ===========================================================================
#  UKB_variability_all.R
#  All R analyses for "Brain connectivity variability in ageing and
#  degenerative diseases" in ONE file, split into self-contained sections.
#
#  HOW TO USE
#  ----------
#  * Edit SECTION 0 once (paths + which sections to run), then either
#      Rscript UKB_variability_all.R
#    or open it in RStudio and run section by section (Ctrl+Shift+Enter on a
#    section header runs that section).
#  * Sections only communicate through files in CFG$res, never through the
#    workspace: each one re-loads what it needs.
#
#  SECTION MAP
#  -----------
#    R0  config                                        -- always run
#    R1  mediation: X(0) -> Vpos/Vneg(2) -> cognition/happiness(3) -- SM T7, ~5 min
#    R2  Cox: incident ICD-10 F-codes                  -- SM T9, ~20-40 min
#
# NOTE: the protein-wide association study (SM T8) now lives in MATLAB
#       (SECTION 9 of UKB_variability_all.m) so that every association model in
#       the paper is fitted with the same function.
#
#  PACKAGES: data.table, lmerTest, survival
# ===========================================================================

## ======================= SECTION 0 · CONFIG ==============================
## Run this first. Only place where paths appear.
if (!exists("CFG")) {

CFG <- list(
  root = Sys.getenv("UKB_ROOT", "/public/home/zhangjie/ZJLab/UKBiobank_Project"),
  proj = Sys.getenv("UKB_PROJ", ""),
  data = Sys.getenv("UKB_DATA", ""),
  res  = Sys.getenv("UKB_RES",  ""),
  tab  = Sys.getenv("UKB_TAB",  ""),
  gene = Sys.getenv("UKB_GENE", "")
)
if (CFG$proj == "") CFG$proj <- file.path(CFG$root, "project", "Variability_Aging")
if (CFG$data == "") CFG$data <- file.path(CFG$root, "data")
if (CFG$res  == "") CFG$res  <- file.path(CFG$proj, "results_pipeline")
if (CFG$tab  == "") CFG$tab  <- file.path(CFG$data, "table")
if (CFG$gene == "") CFG$gene <- file.path(CFG$data, "gene")

CFG$posneg     <- file.path(CFG$res, "phenotypes", "Y360p_PosNeg.txt")
CFG$posneg_z   <- file.path(CFG$res, "phenotypes", "UKB_VPosNeg_z.csv")
CFG$brain_cov  <- file.path(CFG$tab, "UKB_BrainMRICov.txt")
CFG$protein    <- file.path(CFG$data, "protein", "UKB_Protein_BL_withCov.csv")
CFG$phesant    <- file.path(CFG$proj, "PHESANT")          # legacy phenotype CSVs
CFG$fd_max     <- 0.2
CFG$cox_min_events  <- 100                  # keep diagnoses with >= N events
CFG$cox_code_pattern <- "^[A-Z][0-9][0-9]$" # all ICD-10 chapters; use "^F" for mental only
CFG$seed       <- 123
CFG$n_bootstrap <- 5000

dir.create(file.path(CFG$res, "logs"), showWarnings = FALSE, recursive = TRUE)
logmsg <- function(...) {
  msg <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...))
  cat(msg, "\n")
  cat(msg, "\n", file = file.path(CFG$res, "logs", "pipeline_R.log"), append = TRUE)
}

## which sections to run
RUN <- c("mediation", "cox")             # e.g. RUN <- c("cox")
}


## ============== SECTION 1 · MEDIATION ==================================
## X (Instance 0) -> M (Vpos / Vneg, Instance 2) -> Y (cognition / happiness)
##
## Y is measured twice: at Instance 3 (prospective, ~4,100 participants) and at
## Instance 2 (contemporaneous with M, ~30,000 participants). Both are fitted and
## written to ONE file tagged by `outcome_timepoint`, so the prospective model is
## the primary analysis and the Instance-2 model is the well-powered sensitivity
## analysis. The Instance-2 version is cross-sectional between M and Y and cannot
## establish temporal order.
##
## OUTPUT: CFG$res/clinical/SM_T7_mediation.csv
if ("mediation" %in% RUN) {

suppressPackageStartupMessages({ library(data.table) })
set.seed(CFG$seed)
OUT <- file.path(CFG$res, "clinical")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PN  <- fread(CFG$posneg); setnames(PN, 1, "userId")
X0  <- fread(file.path(CFG$phesant, "UKB_Lifestyle_instance_0.csv"))
COV <- fread(CFG$brain_cov, sep = ",",
             select = c("eid","Sex_0_0","AgeAttend_2_0","AgeAttend_0_0",
                        "HeadMotion_2_0","SNR_2_0","Centre_0_0"))
setnames(COV, "eid", "userId")

X_COLS <- intersect(c("x738_0_0","x845_0_0","x1031_0_0","x1160_0_0","x6142_0_0",
                      "x20116_0_0","x20117_0_0","x21001_0_0","x90012_0_0"), names(X0))
message("X: ", paste(X_COLS, collapse = ", "))

# mediator: Pos / Neg, residualised on sex, both ages, head motion, SNR, centre
resid_m <- function(dd, v) {
  d <- dd[!is.na(get(v))]
  m <- lm(as.formula(sprintf("%s ~ Sex_0_0 + AgeAttend_0_0 + AgeAttend_2_0 + HeadMotion_2_0 + SNR_2_0 + factor(Centre_0_0)", v)), data = d)
  d[, resid := resid(m)]
  d[, .(userId, resid)]
}

bootstrap_ab <- function(d, x, m, y, B = CFG$n_bootstrap) {
  dd <- d[!is.na(get(x)) & !is.na(get(m)) & !is.na(get(y))]
  if (nrow(dd) < 500) return(NULL)
  dd[, y_res := resid(lm(as.formula(sprintf("%s ~ Sex_0_0 + AgeAttend_2_0", y)), data = dd))]
  xv <- dd[[x]] - mean(dd[[x]]); mv <- dd[[m]] - mean(dd[[m]]); yv <- dd$y_res - mean(dd$y_res)
  n  <- length(xv)
  ab <- function(w) {
    Sxx <- sum(w*xv*xv); Smm <- sum(w*mv*mv); Sxm <- sum(w*xv*mv)
    Sxy <- sum(w*xv*yv); Smy <- sum(w*mv*yv)
    det <- Sxx*Smm - Sxm^2
    if (!is.finite(det) || det <= 0) return(rep(NA_real_, 4))
    a  <- Sxm / Sxx
    b  <- (Sxx*Smy - Sxm*Sxy) / det
    cp <- (Smm*Sxy - Sxm*Smy) / det
    c(indirect = a*b, a = a, b = b, direct = cp)
  }
  est  <- ab(rep(1, n))
  boot <- vapply(seq_len(B), function(i) ab(tabulate(sample.int(n, n, replace = TRUE), nbins = n))[1], numeric(1))
  boot <- boot[is.finite(boot)]
  ci <- quantile(boot, c(0.025, 0.975))
  data.table(X = x, M = m, Y = y, n = n, indirect = est[1], a = est[2], b = est[3],
             direct = est[4], boot_se = sd(boot), ci_low = ci[1], ci_high = ci[2],
             p_boot = 2 * min(mean(boot <= 0), mean(boot >= 0)),
             prop_mediated = est[1] / (est[1] + est[4]))
}

all_res <- list()
for (inst in c(3, 2)) {
  yfile <- file.path(CFG$phesant, sprintf("UKB_Outcomes_instance_%d.csv", inst))
  if (!file.exists(yfile)) { message("missing ", yfile, " -- skipped"); next }
  Y <- fread(yfile)
  Y_COLS <- intersect(sprintf(c("x20016_%d_0", "x4526_%d_0"), inst), names(Y))
  if (length(Y_COLS) == 0) { message("no outcomes for instance ", inst, " -- skipped"); next }
  message(sprintf("instance %d outcomes: %s", inst, paste(sprintf("%s (n=%d)", Y_COLS,
      vapply(Y_COLS, function(v) sum(!is.na(Y[[v]])), numeric(1))), collapse = ", ")))

  D <- Reduce(function(a, b) merge(a, b, by = "userId", all = FALSE),
              list(PN, COV, X0[, c("userId", X_COLS), with = FALSE],
                   Y[, c("userId", Y_COLS), with = FALSE]))
  Mx <- merge(resid_m(D, "Pos"), resid_m(D, "Neg"), by = "userId", suffixes = c("_Pos", "_Neg"))
  D <- merge(D, Mx, by = "userId")

  res <- rbindlist(lapply(X_COLS, function(x)
    rbindlist(lapply(c("resid_Pos", "resid_Neg"), function(m)
      rbindlist(lapply(Y_COLS, function(y)
        tryCatch(bootstrap_ab(D, x, m, y), error = function(e) NULL)))))), fill = TRUE)
  res[, M := fifelse(M == "resid_Pos", "Vpos", "Vneg")]
  res[, outcome_timepoint := sprintf("instance%d", inst)]
  all_res[[length(all_res) + 1]] <- res
}

res <- rbindlist(all_res, fill = TRUE)
res[, p_bonf := pmin(p_boot * .N, 1)]
setorder(res, outcome_timepoint, p_boot)
fwrite(res, file.path(OUT, "SM_T7_mediation.csv"))
message(sprintf("mediation: %d models, %d with a CI excluding 0",
                nrow(res), sum(res$ci_low * res$ci_high > 0, na.rm = TRUE)))
print(res[(res$ci_low > 0 | res$ci_high < 0)][order(p_boot)][1:min(10, .N),
      .(X, M, Y, outcome_timepoint, n, indirect, ci_low, ci_high, p_boot)])
}


## ============ SECTION 2 · COX (incident ICD-10 diagnoses, >=100 cases) ==========
## Fixes the two defects of the legacy code:
##   (1) event indicator was  as.integer(SurvTime == 0)  -> almost no events
##   (2) the exposure loop was PC1, not Vpos/Vneg
## Diagnoses: every ICD-10 three-character code with >= CFG$cox_min_events events
## (default 100; set CFG$cox_code_pattern <- "^F" to restrict to mental disorders).
## Adds Schoenfeld residual test, median follow-up, events/N, centre strata.
## OUTPUT: CFG$res/clinical/SM_T9_cox.csv
if ("cox" %in% RUN) {

suppressPackageStartupMessages({ library(data.table); library(survival) })
OUT <- file.path(CFG$res, "clinical")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 3.1 inputs -------------------------------------------------------
PN <- fread(CFG$posneg); setnames(PN, 1, "eid")
LAB <- fread(file.path(CFG$tab, "UKB_ICD10_Diseases_Labels.csv"),
             select = c("eid","Sex_0_0","BirthYr_0_0","Centre_0_0","DateAttend_2_0",
                        "DateAttend_3_0","AgeAttend_2_0","BMI_2_0",
                        "Race_1","Race_2","Race_3","Race_4"))
COV <- fread(CFG$brain_cov, sep = ",", select = c("eid","HeadMotion_2_0","SNR_2_0"))
DAT <- fread(file.path(CFG$tab, "UKB_ICD10_Date.csv"))
DEATH <- fread(file.path(CFG$tab, "UKB_date_of_death.csv"))
setnames(DEATH, c("userId","40000_0_0","40000_1_0"), c("eid","death_date","death_date2"), skip_absent = TRUE)
OCC <- fread(file.path(CFG$tab, "UKB_First_Occurrences.csv"))[Data_Type == "Date"]

D <- Reduce(function(a, b) merge(a, b, by = "eid"), list(PN, LAB, COV))
D <- D[HeadMotion_2_0 <= CFG$fd_max]
D[, date2 := as.IDate(DateAttend_2_0)]

# Censoring: end of HES linkage (administrative) or death, whichever is first.
# Do NOT fall back to the imaging date: that sets follow-up to 0 for everyone
# without an event and makes the Cox model degenerate (it produced HRs of 17-46
# with median follow-up 0 in the first run).
if (!exists("ADMIN_END")) ADMIN_END <- as.IDate(Sys.getenv("UKB_ADMIN_END", "2022-10-31"))
D <- merge(D, DEATH[, .(eid, death_date = as.IDate(death_date))], by = "eid", all.x = TRUE)
D[, censor_date := pmin(death_date, ADMIN_END, na.rm = TRUE)]
message(sprintf("censoring at %s (death earlier for %d participants)",
                format(ADMIN_END), sum(!is.na(D$death_date) & D$death_date < ADMIN_END)))

# ---- 3.2 which F-codes to model --------------------------------------
FCODES <- unique(OCC[grepl(CFG$cox_code_pattern, Diseases_Code),
                     .(code = Diseases_Code, chapter = Diseases_Code_Letter,
                       col = paste0("p", Category_ID_sub))], by = "code")
FCODES <- FCODES[col %in% names(DAT)]
message(sprintf("%d ICD-10 codes match %s and have a first-occurrence date column",
                nrow(FCODES), CFG$cox_code_pattern))
D <- merge(D, DAT[, c("eid", FCODES$col), with = FALSE], by = "eid", all.x = TRUE)

# ---- 3.3 one Cox model per diagnosis ---------------------------------
fit_one <- function(code, colname, chap) {
  dd <- copy(D)
  dd[, event_date := as.IDate(get(colname))]
  dd <- dd[is.na(event_date) | event_date > date2]              # drop prevalent cases
  dd[, `:=`(time = as.numeric(event_date - date2) / 365.25,
            event = as.integer(!is.na(event_date)))]
  dd[is.na(time), time := as.numeric(censor_date - date2) / 365.25]
  dd <- dd[!is.na(time) & time > 0]
  if (sum(dd$event, na.rm = TRUE) < CFG$cox_min_events) return(NULL)

  # hazard ratios are reported per SD of the exposure
  dd[, `:=`(Pos_z = as.numeric(scale(Pos)), Neg_z = as.numeric(scale(Neg)))]
  m <- coxph(Surv(time, event) ~ Pos_z + Neg_z + Sex_0_0 + AgeAttend_2_0 +
               Race_1 + Race_2 + Race_3 + Race_4 + HeadMotion_2_0 + SNR_2_0 +
               strata(Centre_0_0), data = dd)
  s <- summary(m); z <- cox.zph(m)$table
  data.table(diagnosis = code, chapter = chap, n = m$n, events = m$nevent,
             median_fu_y = median(dd$time, na.rm = TRUE),
             term = rownames(s$coefficients),
             HR = s$conf.int[, "exp(coef)"], CI_low = s$conf.int[, "lower .95"],
             CI_high = s$conf.int[, "upper .95"],
             p = s$coefficients[, "Pr(>|z|)"],
             ph_p_Pos = z["Pos_z","p"], ph_p_Neg = z["Neg_z","p"])
}

res <- rbindlist(lapply(seq_len(nrow(FCODES)), function(i) {
  if (i %% 50 == 0) message(sprintf("  %d / %d diagnoses", i, nrow(FCODES)))
  tryCatch(fit_one(FCODES$code[i], FCODES$col[i], FCODES$chapter[i]),
           error = function(e) { message(sprintf("  [model failed] %s: %s",
                                                  FCODES$code[i], conditionMessage(e))); NULL })
}), use.names = TRUE, fill = TRUE)
if (nrow(res) == 0) stop("no diagnosis reached 200 events -- check inputs")

n_dx <- uniqueN(res$diagnosis)
res[, p_bonf := pmin(p * n_dx, 1)]
# FDR across the whole phenome scan (exposure terms only)
res[, p_fdr := NA_real_]
idx_exp <- res$term %in% c("Pos_z", "Neg_z")
res[idx_exp, p_fdr := p.adjust(p, method = "BH")]
fwrite(res, file.path(OUT, "SM_T9_cox.csv"))
message(sprintf("R3 done: %d diagnoses, %d rows", n_dx, nrow(res)))

# ---- 3.4 report the two diagnoses the manuscript claims ---------------
print(res[term %in% c("Pos_z","Neg_z") & p < 0.05][order(p),
      .(diagnosis, term, HR = round(HR, 3), CI = sprintf("%.2f-%.2f", CI_low, CI_high),
        p = signif(p, 3), events, n)])
for (dx in c("F32","F17")) {
  r <- res[diagnosis == dx & term %in% c("Pos_z","Neg_z")]
  if (nrow(r)) {
    message(sprintf("%s: Vpos HR=%.3f (%.3f-%.3f) p=%.3g | Vneg HR=%.3f p=%.3g | events=%d/%d | median fu=%.1f y",
                    dx, r[term=="Pos_z", HR], r[term=="Pos_z", CI_low], r[term=="Pos_z", CI_high],
                    r[term=="Pos_z", p], r[term=="Neg_z", HR], r[term=="Neg_z", p],
                    r$events[1], r$n[1], r$median_fu_y[1]))
  } else message(sprintf("%s: <200 events, not modelled", dx))
}
}
