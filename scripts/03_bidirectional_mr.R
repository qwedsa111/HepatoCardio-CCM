#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 2:
#   Bidirectional Two-Sample Mendelian Randomization (MR)
#   Exposure / Outcome 1: Liver Cirrhosis (GCST90319877, local .h.tsv.gz,
#                         15,225 cases / 1,564,786 controls, European)
#   Exposure / Outcome 2: Heart Failure (ebi-a-GCST009541, IEU OpenGWAS,
#                         47,309 cases / 930,014 controls, European)
#
# Prerequisite:
#   Configure OPENGWAS_JWT in ~/.Renviron and Restart R before running!
#
# Usage (from HepatoCardio-CCM/ working directory):
#   source("03_bidirectional_mr.R")
# ==============================================================================

options(stringsAsFactors = FALSE, timeout = 600)

# ---- 1. Install / Load Required Packages -------------------------------------
ensure_mr_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("[Install] Installing %s from MRCIEU r-universe / CRAN ...", pkg))
    install.packages(
      pkg,
      repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org")
    )
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

ensure_mr_pkg("data.table")
ensure_mr_pkg("dplyr")
ensure_mr_pkg("ggplot2")
ensure_mr_pkg("ieugwasr")
ensure_mr_pkg("TwoSampleMR")

# ---- 2. Verify OpenGWAS JWT Token & Local GWAS File --------------------------
jwt <- Sys.getenv("OPENGWAS_JWT")
if (!nzchar(jwt)) {
  stop(paste(
    "OPENGWAS_JWT is not set!",
    "1) Go to https://api.opengwas.io/profile/ and generate a 14-day JWT token.",
    "2) Run: writeLines('OPENGWAS_JWT=\"YOUR_TOKEN\"', '~/.Renviron')",
    "3) In RStudio click Session -> Restart R, then re-run source('03_bidirectional_mr.R').",
    sep = "\n"
  ))
}
message(sprintf("[Auth] OPENGWAS_JWT detected (length = %d).", nchar(jwt)))

gwas_file <- "data/raw/gwas/GCST90319877.h.tsv.gz"
if (!file.exists(gwas_file)) {
  stop("Local cirrhosis GWAS file not found: ", gwas_file)
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/02_mr", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# ---- 3. Load Local Cirrhosis GWAS (GCST90319877) -----------------------------
message("\n[Load] Reading GCST90319877.h.tsv.gz (404 MB, ~20-40 sec) ...")
cirr_cols <- c(
  "rsid", "chromosome", "base_pair_location",
  "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency",
  "p_value", "samplesize"
)
cirr_dt <- data.table::fread(
  gwas_file,
  select = cirr_cols,
  nThread = max(1L, data.table::getDTthreads() - 1L)
)
message(sprintf("[Load] Loaded %d variants from GCST90319877.", nrow(cirr_dt)))

# Keep valid rsIDs and finite effect estimates
cirr_dt <- cirr_dt[
  !is.na(rsid) & grepl("^rs[0-9]+$", rsid) &
    is.finite(beta) & is.finite(standard_error) & standard_error > 0 &
    is.finite(p_value) & p_value > 0
]
# Deduplicate rsIDs keeping smallest p-value
data.table::setorder(cirr_dt, p_value)
cirr_dt <- cirr_dt[!duplicated(rsid)]

# Helper to compute R2 and F-statistic (and run full MR + diagnostics)
run_mr_suite <- function(dat_harm, direction_label, prefix) {
  # Filter to palindromic-safe / mr_keep == TRUE
  dat_keep <- dat_harm[dat_harm$mr_keep, , drop = FALSE]
  if (nrow(dat_keep) == 0) {
    stop(sprintf("[%s] No SNPs left after harmonization!", direction_label))
  }

  dat_keep$F_stat <- (dat_keep$beta.exposure / dat_keep$se.exposure)^2
  mean_F <- mean(dat_keep$F_stat, na.rm = TRUE)
  min_F  <- min(dat_keep$F_stat, na.rm = TRUE)

  write.csv(dat_keep, file.path("results/02_mr", paste0(prefix, "_harmonised_snps.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")

  # Primary + sensitivity MR methods
  methods <- c(
    "mr_ivw",
    "mr_weighted_median",
    "mr_egger_regression",
    "mr_weighted_mode",
    "mr_simple_mode"
  )
  mr_res <- TwoSampleMR::mr(dat_keep, method_list = methods)
  mr_or  <- TwoSampleMR::generate_odds_ratios(mr_res)
  mr_or$direction <- direction_label
  write.csv(mr_or, file.path("results/02_mr", paste0(prefix, "_mr_results.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")

  # Heterogeneity, Pleiotropy, Steiger, Single-SNP, Leave-one-out
  het <- tryCatch(TwoSampleMR::mr_heterogeneity(dat_keep), error = function(e) NULL)
  plt <- tryCatch(TwoSampleMR::mr_pleiotropy_test(dat_keep), error = function(e) NULL)
  stg <- tryCatch(TwoSampleMR::directionality_test(dat_keep), error = function(e) NULL)
  ss  <- tryCatch(TwoSampleMR::mr_singlesnp(dat_keep), error = function(e) NULL)
  loo <- tryCatch(TwoSampleMR::mr_leaveoneout(dat_keep), error = function(e) NULL)

  if (!is.null(het)) write.csv(het, file.path("results/02_mr", paste0(prefix, "_heterogeneity.csv")), row.names = FALSE)
  if (!is.null(plt)) write.csv(plt, file.path("results/02_mr", paste0(prefix, "_pleiotropy.csv")), row.names = FALSE)
  if (!is.null(stg)) write.csv(stg, file.path("results/02_mr", paste0(prefix, "_steiger.csv")), row.names = FALSE)
  if (!is.null(ss))  write.csv(ss,  file.path("results/02_mr", paste0(prefix, "_singlesnp.csv")), row.names = FALSE)
  if (!is.null(loo)) write.csv(loo, file.path("results/02_mr", paste0(prefix, "_leaveoneout.csv")), row.names = FALSE)

  # Diagnostic plots
  p_scat <- TwoSampleMR::mr_scatter_plot(mr_res, dat_keep)[[1]] +
    theme_bw(base_size = 11) +
    labs(title = paste0("MR Scatter Plot: ", direction_label))
  ggsave(file.path("figures", paste0("Fig_Step2_MR_scatter_", prefix, ".png")),
         p_scat, width = 7, height = 5.5, dpi = 300)

  if (!is.null(loo) && nrow(dat_keep) >= 3) {
    p_loo <- TwoSampleMR::mr_leaveoneout_plot(loo)[[1]] +
      theme_bw(base_size = 10) +
      labs(title = paste0("Leave-One-Out Sensitivity: ", direction_label))
    ggsave(file.path("figures", paste0("Fig_Step2_MR_leaveoneout_", prefix, ".png")),
           p_loo, width = 7, height = max(5, nrow(dat_keep) * 0.22), dpi = 300, limitsize = FALSE)
  }

  if (!is.null(ss) && nrow(dat_keep) >= 3) {
    p_fun <- TwoSampleMR::mr_funnel_plot(ss)[[1]] +
      theme_bw(base_size = 11) +
      labs(title = paste0("Funnel Plot: ", direction_label))
    ggsave(file.path("figures", paste0("Fig_Step2_MR_funnel_", prefix, ".png")),
           p_fun, width = 6.5, height = 5.5, dpi = 300)
  }

  # Sensitivity summary row
  ivw_het_p <- if (!is.null(het) && any(het$method == "Inverse variance weighted")) {
    het$Q_pval[het$method == "Inverse variance weighted"][1]
  } else NA_real_
  egger_int_p <- if (!is.null(plt) && nrow(plt) > 0) plt$pval[1] else NA_real_
  steiger_dir <- if (!is.null(stg) && nrow(stg) > 0) stg$correct_causal_direction[1] else NA
  steiger_p   <- if (!is.null(stg) && nrow(stg) > 0) stg$steiger_pval[1] else NA_real_

  sens_row <- data.frame(
    Direction               = direction_label,
    n_SNPs                  = nrow(dat_keep),
    Mean_F                  = round(mean_F, 2),
    Min_F                   = round(min_F, 2),
    IVW_Cochran_Q_pval      = ivw_het_p,
    Egger_Intercept_pval    = egger_int_p,
    Steiger_Correct_Dir     = steiger_dir,
    Steiger_pval            = steiger_p,
    stringsAsFactors = FALSE
  )

  list(mr_or = mr_or, sens = sens_row)
}

# ==============================================================================
# DIRECTION 1 (FORWARD): Cirrhosis (GCST90319877) -> Heart Failure (ebi-a-GCST009541)
# ==============================================================================
message("\n================ [Forward MR] Cirrhosis -> Heart Failure ================")
cirr_sig <- as.data.frame(cirr_dt[p_value < 5e-8])
cirr_sig$F_stat <- (cirr_sig$beta / cirr_sig$standard_error)^2
cirr_sig <- cirr_sig[cirr_sig$F_stat > 10, , drop = FALSE]
message(sprintf("[Forward] %d genome-wide significant SNPs (p < 5e-8, F > 10) before clumping.", nrow(cirr_sig)))
saveRDS(cirr_sig, "data/processed/GCST90319877_p5e8.rds")

exp_cirr_raw <- TwoSampleMR::format_data(
  cirr_sig,
  type             = "exposure",
  snp_col          = "rsid",
  beta_col         = "beta",
  se_col           = "standard_error",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col          = "effect_allele_frequency",
  pval_col         = "p_value",
  samplesize_col   = "samplesize",
  chr_col          = "chromosome",
  pos_col          = "base_pair_location"
)
exp_cirr_raw$exposure <- "Liver Cirrhosis (GCST90319877)"
exp_cirr_raw$id.exposure <- "GCST90319877"

message("[Forward] Clumping exposure SNPs (r2 = 0.001, kb = 10000, EUR) via OpenGWAS ...")
exp_cirr <- TwoSampleMR::clump_data(exp_cirr_raw, clump_kb = 10000, clump_r2 = 0.001, pop = "EUR")
message(sprintf("[Forward] %d independent IVs retained after LD clumping.", nrow(exp_cirr)))

message("[Forward] Extracting outcome SNPs from Heart Failure (ebi-a-GCST009541) ...")
out_hf <- TwoSampleMR::extract_outcome_data(
  snps     = exp_cirr$SNP,
  outcomes = "ebi-a-GCST009541",
  proxies  = TRUE
)
out_hf$outcome <- "Heart Failure (ebi-a-GCST009541)"

dat_fwd <- TwoSampleMR::harmonise_data(exposure_dat = exp_cirr, outcome_dat = out_hf, action = 2)
res_fwd <- run_mr_suite(dat_fwd, "Cirrhosis -> Heart Failure", "forward_cirrhosis_to_HF")

# ==============================================================================
# DIRECTION 2 (REVERSE): Heart Failure (ebi-a-GCST009541) -> Cirrhosis (GCST90319877)
# ==============================================================================
message("\n================ [Reverse MR] Heart Failure -> Cirrhosis ================")
exp_hf <- TwoSampleMR::extract_instruments(
  outcomes = "ebi-a-GCST009541",
  p1       = 5e-8,
  clump    = TRUE,
  r2       = 0.001,
  kb       = 10000
)
exp_hf$exposure <- "Heart Failure (ebi-a-GCST009541)"
exp_hf$F_stat   <- (exp_hf$beta.exposure / exp_hf$se.exposure)^2
exp_hf          <- exp_hf[exp_hf$F_stat > 10, , drop = FALSE]
message(sprintf("[Reverse] %d independent Heart Failure IVs (p < 5e-8, F > 10).", nrow(exp_hf)))

# Match HF IVs directly in local Cirrhosis GWAS table
cirr_out_df <- as.data.frame(cirr_dt[rsid %in% exp_hf$SNP])
message(sprintf("[Reverse] Matched %d / %d HF IVs in local GCST90319877.", nrow(cirr_out_df), nrow(exp_hf)))

out_cirr <- TwoSampleMR::format_data(
  cirr_out_df,
  type              = "outcome",
  snp_col           = "rsid",
  beta_col          = "beta",
  se_col            = "standard_error",
  effect_allele_col = "effect_allele",
  other_allele_col  = "other_allele",
  eaf_col           = "effect_allele_frequency",
  pval_col          = "p_value",
  samplesize_col    = "samplesize",
  chr_col           = "chromosome",
  pos_col           = "base_pair_location"
)
out_cirr$outcome    <- "Liver Cirrhosis (GCST90319877)"
out_cirr$id.outcome <- "GCST90319877"

dat_rev <- TwoSampleMR::harmonise_data(exposure_dat = exp_hf, outcome_dat = out_cirr, action = 2)
res_rev <- run_mr_suite(dat_rev, "Heart Failure -> Cirrhosis", "reverse_HF_to_cirrhosis")

# ==============================================================================
# COMBINED SUMMARY TABLES & BIDIRECTIONAL FOREST PLOT
# ==============================================================================
combined_mr   <- dplyr::bind_rows(res_fwd$mr_or, res_rev$mr_or)
combined_sens <- dplyr::bind_rows(res_fwd$sens,  res_rev$sens)

write.csv(combined_mr,   "results/02_mr/00_MR_summary_combined.csv",     row.names = FALSE, fileEncoding = "UTF-8")
write.csv(combined_sens, "results/02_mr/00_MR_sensitivity_summary.csv",  row.names = FALSE, fileEncoding = "UTF-8")

# Publication-ready Bidirectional Forest Plot
forest_df <- combined_mr %>%
  dplyr::filter(method %in% c("Inverse variance weighted", "Weighted median", "MR Egger", "Weighted mode")) %>%
  dplyr::mutate(
    method = factor(method, levels = rev(c("Inverse variance weighted", "Weighted median", "MR Egger", "Weighted mode"))),
    label_or = sprintf("OR = %.3f (%.3f-%.3f), P = %.2e", or, or_lci95, or_uci95, pval),
    sig_flag = ifelse(pval < 0.05, "P < 0.05", "P >= 0.05")
  )

p_forest <- ggplot(forest_df, aes(x = or, y = method, color = sig_flag)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = or_lci95, xmax = or_uci95), height = 0.22, linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = c("P < 0.05" = "#C0392B", "P >= 0.05" = "#2B5B84")) +
  facet_wrap(~ direction, ncol = 1, scales = "free_x") +
  theme_bw(base_size = 11) +
  labs(
    title = "HepatoCardio-CCM: Bidirectional Two-Sample MR (Cirrhosis <-> Heart Failure)",
    x = "Odds Ratio (95% CI)",
    y = NULL,
    color = "Significance"
  ) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"))

ggsave("figures/Fig_Step2_MR_forest_summary.png", p_forest, width = 8.5, height = 5.5, dpi = 300)

message("\n================ Bidirectional MR Summary ================")
print(combined_mr[, c("direction", "method", "nsnp", "or", "or_lci95", "or_uci95", "pval")])
message("\n================ Sensitivity Diagnostics ================")
print(combined_sens)
message("\n[Done] Step 2 finished! Please upload results/02_mr/00_MR_summary_combined.csv and 00_MR_sensitivity_summary.csv.")
