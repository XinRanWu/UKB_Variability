library(ggplot2)
library(ggseg)
library(dplyr)

br <- read.csv("02_Data_and_Results/results_20261215/structure/SM_T5_BrainWES.csv", stringsAsFactors = FALSE)

# Exact 1-to-1 mapping from UKB BrainWES abbreviations to Desikan-Killiany ggseg labels
abbr_map <- c(
  BST   = "bankssts",
  CACg  = "caudalanteriorcingulate",
  CMF   = "caudalmiddlefrontal",
  Cu    = "cuneus",
  En    = "entorhinal",
  Fu    = "fusiform",
  IP    = "inferiorparietal",
  IT    = "inferiortemporal",
  IstCg = "isthmuscingulate",
  LO    = "lateraloccipital",
  LOrF  = "lateralorbitofrontal",
  Lg    = "lingual",
  MOrF  = "medialorbitofrontal",
  MT    = "middletemporal",
  PaH   = "parahippocampal",
  PaC   = "paracentral",
  Op    = "parsopercularis",
  Or    = "parsorbitalis",
  Tr    = "parstriangularis",
  PerCa = "pericalcarine",
  PoC   = "postcentral",
  PoCg  = "posteriorcingulate",
  PreC  = "precentral",
  PreCu = "precuneus",
  RoACg = "rostralanteriorcingulate",
  RoMF  = "rostralmiddlefrontal",
  SF    = "superiorfrontal",
  SP    = "superiorparietal",
  ST    = "superiortemporal",
  SM    = "supramarginal",
  Fp    = "frontalpole",
  TrT   = "transversetemporal",
  Ins   = "insula"
)

build_mod <- function(prefix, mod_label, p_thresh_bonf = NULL) {
  # Match prefix_L_abbr_2_0 and prefix_R_abbr_2_0
  rows <- list()
  for (hemi_u in c("L", "R")) {
    hemi_l <- ifelse(hemi_u == "L", "lh", "rh")
    for (ab in names(abbr_map)) {
      idp_name <- paste0(prefix, "_", hemi_u, "_", ab, "_2_0")
      idx <- which(br$idp == idp_name)
      if (length(idx) == 1) {
        r <- br[idx, ]
        # For Cortical volume (stored in class='other' in SM_T5_BrainWES), apply family-wise Bonferroni across 66 cortical volume parcels (or use existing pos_p_bonf if <0.05)
        sig_p <- if (is.null(p_thresh_bonf)) (r$pos_p_bonf < 0.05) else (r$pos_p < p_thresh_bonf)
        sig_n <- if (is.null(p_thresh_bonf)) (r$neg_p_bonf < 0.05) else (r$neg_p < p_thresh_bonf)
        lbl <- paste0(hemi_l, "_", abbr_map[[ab]])
        rows[[length(rows) + 1]] <- data.frame(
          label = lbl, modality = mod_label, exposure = "Vpos",
          beta = ifelse(sig_p, r$pos_beta, NA_real_), stringsAsFactors = FALSE
        )
        rows[[length(rows) + 1]] <- data.frame(
          label = lbl, modality = mod_label, exposure = "Vneg",
          beta = ifelse(sig_n, r$neg_beta, NA_real_), stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}

df_th  <- build_mod("Thickness", "Cortical thickness", NULL)
df_ar  <- build_mod("Area",      "Surface area",       NULL)
df_vol <- build_mod("Vol",       "Cortical volume",    0.05 / 66)

df_all <- rbind(df_th, df_ar, df_vol)
df_all$modality <- factor(df_all$modality, levels = c("Cortical thickness", "Surface area", "Cortical volume"))
df_all$exposure <- factor(df_all$exposure, levels = c("Vpos", "Vneg"))

cat("Significant cortical parcels rendered:\n")
print(aggregate(!is.na(beta) ~ exposure + modality, data = df_all, FUN = sum))

# Clamp color scale symmetrically at ±0.065 to match effect range cleanly
vmax <- 0.065
df_all$beta_plot <- pmax(pmin(df_all$beta, vmax), -vmax)

p <- df_all %>% group_by(exposure, modality) %>% ggplot() +
  geom_brain(
    atlas = dk(),
    mapping = aes(fill = beta_plot),
    position = position_brain(hemi ~ view),
    color = "#555555",
    linewidth = 0.16
  ) +
  facet_grid(exposure ~ modality, switch = "y") +
  scale_fill_gradientn(
    colours = c("#2166ac", "#67a9cf", "#f7f7f7", "#ef8a62", "#b2182b"),
    limits = c(-vmax, vmax),
    na.value = "#EAEAEA",
    name = expression(paste("Standardized ", beta)),
    breaks = c(-0.06, -0.03, 0, 0.03, 0.06),
    labels = c("-0.06", "-0.03", "0", "+0.03", "+0.06")
  ) +
  theme_void(base_size = 9, base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    strip.text.x = element_text(size = 9.5, face = "bold", color = "#111111", margin = margin(b = 4)),
    strip.text.y.left = element_text(size = 9.5, face = "bold", angle = 0, color = "#111111", margin = margin(r = 6)),
    strip.placement = "outside",
    panel.spacing.x = unit(0.6, "lines"),
    panel.spacing.y = unit(0.5, "lines"),
    legend.position = "right",
    legend.title = element_text(size = 8.0, color = "#111111"),
    legend.text = element_text(size = 7.2, color = "#222222"),
    legend.key.height = unit(1.1, "cm"),
    legend.key.width = unit(0.32, "cm"),
    plot.margin = margin(4, 6, 4, 6)
  )

ggsave("/Users/xinranwu/.gemini/antigravity/brain/b089179f-c216-41fe-ae40-3b5c19af4430/scratch/fig4c_brain.png",
       p, width = 7.4, height = 3.2, dpi = 600, bg = "white")
cat("Saved fig4c_brain.png\n")
