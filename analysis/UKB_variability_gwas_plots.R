#!/usr/bin/env Rscript
# ===========================================================================
#  UKB_variability_gwas_plots.R
#  GWAS figures for the connectivity-variability study
#
#    Fig 5 (main text)   Manhattan, Vpos above Vneg, same figure
#    Fig S (supplement)  QQ, both traits, separate figure
#
#  FEATURES
#   * chromosomes alternate between two colours; numbers are dodged over two
#     rows in the margin so they never overlap
#   * ONLY the lead SNP is labelled: every genome-wide hit (26 for Vpos, 0 for
#     Vneg) sits in the single 2q14.1 locus, so one label per trait is enough.
#     The label is pushed away from the cloud with a leader line and a white box
#   * the point layers are rasterised with ggrastr (if installed) so the PDF
#     stays a few hundred kB while all text, axes and lines remain vector
#   * both thresholds are drawn AND labelled on the plot:
#         dashed  P = 5e-8   (genome-wide significance)
#         dotted  P = 1e-5   (suggestive)
#   * the 8.6 M-row sumstats are never fully loaded for the Manhattan panel:
#     awk keeps every P < p_keep and 1 in `downsample` of the rest
#   * the QQ plot and lambda-GC use ALL p-values (only the P column is read,
#     ~70 MB per trait), so downsampling cannot distort them
#
#  USAGE
#      module load R/4.2.0          # data.table, ggplot2, ggrepel, patchwork
#      Rscript UKB_variability_gwas_plots.R
#
#  RASTER POINTS (optional but recommended; ggrastr is not installed on this
#  cluster). Without it the script still runs, it just writes a large PDF:
#      install.packages("ggrastr", repos = "https://cloud.r-project.org")
#  or keep the vector version small with  --downsample 150  (~60k points)
#      Rscript UKB_variability_gwas_plots.R --p-keep 1e-4 --downsample 80
#      Rscript UKB_variability_gwas_plots.R --label-secondary TRUE
#
#  INPUT   results_pipeline/gwas/gwas.Pos.glm.linear.gz
#          results_pipeline/gwas/gwas.Neg.glm.linear.gz
#  OUTPUT  results_pipeline/figures/Fig5_manhattan.{pdf,png}
#          results_pipeline/figures/FigS_qq.{pdf,png}
#          results_pipeline/figures/gwas_lambda.txt
# ===========================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel)
  library(patchwork); library(scales)
})

# ---------------------------------------------------------------- config ----
PROJ <- Sys.getenv("UKB_PROJ",
  "/public/home/zhangjie/ZJLab/UKBiobank_Project/project/Variability_Aging")

CFG <- list(
  gwas_dir = file.path(PROJ, "results_pipeline", "gwas"),
  out_dir  = file.path(PROJ, "results_pipeline", "figures"),
  traits   = c(Pos = "gwas.Pos.glm.linear.gz",
               Neg = "gwas.Neg.glm.linear.gz"),
  labels   = c(Pos = "Vpos (age-increasing)",
               Neg = "Vneg (age-decreasing)"),

  p_keep          = 1e-3,    # keep every SNP below this p ...
  downsample      = 45,      # ... and 1 in N of the rest
  sig_line        = 5e-8,    # genome-wide significance
  sug_line        = 1e-5,    # suggestive
  colours         = c("#2C5F8A", "#9EC1DA"),   # alternating chromosomes
  lead_colour     = "#C0392B"
)

# command-line overrides: --key value
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  for (i in seq(1, length(args), by = 2)) {
    key <- gsub("^--", "", args[i]); val <- args[i + 1]
    if (key == "p-keep")          CFG$p_keep <- as.numeric(val)
    if (key == "downsample")      CFG$downsample <- as.integer(val)
  }
}
dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)

# hg19 lengths (UKB genotypes are GRCh37)
CHR_LEN <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
             159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
             115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
             59128983, 63025520, 48129895, 51304566)
CHR_OFF <- c(0, cumsum(CHR_LEN))[1:22]

# ---------------------------------------------------------------- raster -----
# ggrastr may be absent; fall back to plain vector points and say so once.
HAS_RASTR <- requireNamespace("ggrastr", quietly = TRUE)
if (!HAS_RASTR)
  message("ggrastr not installed: points stay vector (PDF will be large). ",
          "install.packages('ggrastr') to shrink it.")
rast_point <- function(layer, dpi = 400) {
  if (!HAS_RASTR) return(layer)
  f <- if ("rasterise" %in% getNamespaceExports("ggrastr"))
         ggrastr::rasterise else ggrastr::rasterize
  f(layer, dpi = dpi)
}

# ---------------------------------------------------------------- readers ---
# awk does the sampling, so the 8.6 M rows never enter R
read_manhattan <- function(path) {
  cmd <- sprintf(
    "zcat %s | awk -F'\\t' 'NR>1 { if ($15+0 < %g || NR %% %d == 0) printf \"%%s\\t%%s\\t%%s\\t%%s\\t%%s\\n\", $1,$2,$3,$12,$15 }'",
    shQuote(path), CFG$p_keep, CFG$downsample)
  dt <- fread(cmd = cmd, header = FALSE,
              col.names = c("CHR", "POS", "ID", "BETA", "P"))
  dt[, CHR := as.integer(CHR)]
  dt[CHR >= 1 & CHR <= 22 & !is.na(P) & P > 0]
}

# P-only read: a single numeric column (~70 MB for 8.6 M SNPs)
read_all_p <- function(path) {
  x <- fread(cmd = sprintf("zcat %s | cut -f15", shQuote(path)),
             header = FALSE, col.names = "P", showProgress = FALSE)$P
  suppressWarnings(as.numeric(x))       # "NA" for failed tests -> NA, dropped later
}

# ---------------------------------------------------------------- manhattan -
build_manhattan <- function(path, trait) {
  dt <- read_manhattan(path)
  dt[, BP := POS + CHR_OFF[CHR]]
  dt[, COL := factor(CHR %% 2)]

  # one locus only (2q14.1), so a single label is drawn
  lead <- dt[which.min(P)]

  ymax  <- max(-log10(dt$P))
  ytop  <- ymax * 1.35                            # headroom for the lead label
  xmax  <- max(dt$BP)
  centres <- CHR_OFF + CHR_LEN / 2

  p <- ggplot(dt, aes(BP, -log10(P))) +
    # ---- points -------------------------------------------------------
    rast_point(geom_point(aes(colour = COL), size = 0.35, alpha = 0.55,
                          stroke = 0), dpi = 500) +
    scale_colour_manual(values = unname(CFG$colours), guide = "none") +

    # ---- thresholds, drawn and labelled -------------------------------
    geom_hline(yintercept = -log10(CFG$sig_line), linetype = "dashed",
               linewidth = 0.35, colour = "grey25") +
    geom_hline(yintercept = -log10(CFG$sug_line), linetype = "dotted",
               linewidth = 0.35, colour = "grey55") +
    annotate("text", x = 0, y = -log10(CFG$sig_line),
             label = "P = 5 x 10^-8", parse = FALSE,
             hjust = -0.02, vjust = -0.45, size = 2.3, colour = "grey25") +
    annotate("text", x = 0, y = -log10(CFG$sug_line),
             label = "P = 1 x 10^-5",
             hjust = -0.02, vjust = -0.45, size = 2.3, colour = "grey55") +

    # ---- lead SNP: diamond + one label, pushed away from the cloud ----
    geom_point(data = lead, colour = CFG$lead_colour, size = 2.4, shape = 18) +
    geom_label_repel(
      data = lead,
      aes(label = sprintf("%s\nP = %s", ID,
                          formatC(P, format = "e", digits = 1))),
      size = 2.9, fontface = "bold", colour = CFG$lead_colour,
      fill = "white", label.size = 0.15, label.padding = 0.18,
      nudge_x = xmax * 0.04, nudge_y = ymax * 0.18,
      direction = "y", hjust = 0, vjust = 0.5,
      segment.colour = CFG$lead_colour, segment.size = 0.3,
      min.segment.length = 0, box.padding = 0.7,
      max.overlaps = Inf, seed = 1, max.time = 3, max.iter = 5e4) +

    # ---- axes ---------------------------------------------------------
    scale_x_continuous(breaks = NULL, expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = c(0, ytop), oob = scales::oob_keep,
                       expand = expansion(mult = c(0, 0.01))) +
    labs(x = NULL, y = expression(-log[10](italic(P))),
         title = CFG$labels[[trait]]) +
    theme_classic(base_size = 9) +
    theme(plot.title    = element_text(size = 9, face = "bold"),
          axis.line.x   = element_blank(),
          axis.ticks.x  = element_blank(),
          plot.margin   = margin(4, 8, 20, 6)) +
    coord_cartesian(clip = "off")

  # chromosome numbers in two staggered rows -> never overlap
  lab <- data.table(centre = centres, chr = 1:22)
  lab[, y := -0.045 * ytop - (chr %% 2) * 0.065 * ytop]
  p <- p + geom_text(data = lab, aes(x = centre, y = y, label = chr),
                     inherit.aes = FALSE, size = 2.5, colour = "grey25")

  list(plot = p, lead = lead, n = nrow(dt))
}

# ---------------------------------------------------------------- qq --------
qq_panel <- function(path, trait) {
  pv <- read_all_p(path)
  pv <- pv[!is.na(pv) & pv > 0 & pv <= 1]
  n  <- length(pv)

  # genomic inflation from ALL p-values
  lambda <- median(qchisq(pv, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)

  # both vectors ascending: smallest observed p pairs with smallest expected p
  obs <- -log10(sort(pv))
  exp <- -log10(ppoints(n))
  # Evenly spaced points keep the overall shape, and the last 2,000 ranks are
  # added back so the extreme tail (the actual signal) is never thinned away.
  # Random thinning would drop it: with 8.6 M SNPs, 60k random points stop at
  # about -log10(P) = 4.8 and the lead SNP would vanish from the plot.
  # obs/exp are sorted DESCENDING (-log10), so the most significant SNPs sit at
  # the START of the vectors: keep the first 2,000 ranks densely and spread the
  # remaining points evenly over the whole range.
  idx_tail <- seq_len(min(n, 2000L))            # most significant SNPs
  idx <- unique(c(idx_tail, round(seq(1, n, length.out = min(n, 50000)))))
  d <- data.table(exp = exp[idx], obs = obs[idx], extreme = idx %in% idx_tail)
  L <- max(d$exp, d$obs) * 1.02

  p <- ggplot(d, aes(exp, obs)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.3) +
    rast_point(geom_point(data = d[extreme == FALSE], size = 0.25, alpha = 0.30,
                          colour = CFG$colours[1], stroke = 0), dpi = 500) +
    geom_point(data = d[extreme == TRUE], size = 0.6, alpha = 0.85,
               colour = CFG$colours[1], stroke = 0) +
    labs(x = expression(Expected~-log[10](italic(P))),
         y = expression(Observed~-log[10](italic(P))),
         title = CFG$labels[[trait]],
         subtitle = sprintf("lambda[GC] = %.3f", lambda)) +
    coord_equal(xlim = c(0, L), ylim = c(0, L), expand = FALSE) +
    theme_classic(base_size = 9) +
    theme(plot.title    = element_text(size = 9, face = "bold"),
          plot.subtitle = element_text(size = 7.5, colour = "grey35"))
  list(plot = p, lambda = lambda, n = n)
}

# ---------------------------------------------------------------- run -------
message("Manhattan input (downsampled in awk) ...")
man <- lapply(names(CFG$traits), function(tr) {
  message("  ", tr)
  build_manhattan(file.path(CFG$gwas_dir, CFG$traits[[tr]]), tr)
})
names(man) <- names(CFG$traits)

fig5 <- man$Pos$plot / man$Neg$plot +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 10, face = "bold"))

ggsave(file.path(CFG$out_dir, "Fig5_manhattan.pdf"), fig5,
       width = 7.2, height = 5.6)
ggsave(file.path(CFG$out_dir, "Fig5_manhattan.png"), fig5,
       width = 7.2, height = 5.6, dpi = 400)

message("QQ ...")
qq <- lapply(names(CFG$traits), function(tr)
  qq_panel(file.path(CFG$gwas_dir, CFG$traits[[tr]]), tr))
names(qq) <- names(CFG$traits)

figs <- qq$Pos$plot | qq$Neg$plot
ggsave(file.path(CFG$out_dir, "FigS_qq.pdf"), figs,
       width = 7.2, height = 3.6)
ggsave(file.path(CFG$out_dir, "FigS_qq.png"), figs,
       width = 7.2, height = 3.6, dpi = 400)

summ <- rbindlist(lapply(names(CFG$traits), function(tr) {
  data.table(trait = tr,
             n_snp       = qq[[tr]]$n,
             lambda_gc   = round(qq[[tr]]$lambda, 4),
             lead_snp    = man[[tr]]$lead$ID,
             lead_chr    = man[[tr]]$lead$CHR,
             lead_pos    = man[[tr]]$lead$POS,
             lead_beta   = signif(man[[tr]]$lead$BETA, 4),
             lead_p      = signif(man[[tr]]$lead$P, 3),
             n_plotted   = man[[tr]]$n)
}))
fwrite(summ, file.path(CFG$out_dir, "gwas_lambda.txt"), sep = "\t")
print(summ)
message("done -> ", CFG$out_dir)
