#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 3b:
#   Publication-Ready 4-Cohort Diagnostic ROC Curves & Priority Heatmap
#   Core 5 Panel: LUM, ASPN, MFAP4, CTSK, CCL5 (+ STEAP3 & LTBP2 complements)
#
# Usage (from HepatoCardio-CCM/ working directory):
#   source("05_plot_step3_roc_and_priority.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(pROC)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

dir.create("figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/03_candidates", recursive = TRUE, showWarnings = FALSE)

core_genes <- c("LUM", "ASPN", "MFAP4", "CTSK", "CCL5", "STEAP3", "LTBP2")
gene_colors <- c(
  "LUM"    = "#C0392B",
  "ASPN"   = "#E67E22",
  "MFAP4"  = "#2980B9",
  "CTSK"   = "#8E44AD",
  "CCL5"   = "#16A085",
  "STEAP3" = "#2C3E50",
  "LTBP2"  = "#D4AC0D"
)

cohorts <- list(
  list(id = "GSE14323",  title = "A. GSE14323 (Liver: Cirrhosis vs Normal)",    path = "data/processed/GSE14323_clean.rds"),
  list(id = "GSE25097",  title = "B. GSE25097 (Liver: Cirrhosis vs Healthy)",   path = "data/processed/GSE25097_clean.rds"),
  list(id = "GSE57338",  title = "C. GSE57338 (Heart: HF vs Non-Failing)",      path = "data/processed/GSE57338_clean.rds"),
  list(id = "GSE116250", title = "D. GSE116250 (Heart: HF vs Non-Failing)",     path = "data/processed/GSE116250_clean.rds")
)

# ---- 1. Build Multi-Cohort ROC Coordinate Table ------------------------------
roc_rows <- list()
auc_summary <- list()

for (coh in cohorts) {
  obj <- readRDS(coh$path)
  mat <- obj$expr
  y   <- factor(obj$group, levels = c("Control", "Disease"))

  for (g in core_genes) {
    if (!(g %in% rownames(mat))) next
    vals <- as.numeric(mat[g, ])
    ok   <- is.finite(vals)
    r    <- pROC::roc(y[ok], vals[ok], quiet = TRUE, direction = "auto")
    ci_v <- as.numeric(pROC::ci.auc(r))
    auc_v <- as.numeric(pROC::auc(r))

    roc_rows[[length(roc_rows) + 1]] <- data.frame(
      cohort = coh$title,
      gene   = g,
      fpr    = 1 - r$specificities,
      tpr    = r$sensitivities,
      label  = sprintf("%s (AUC=%.3f)", g, auc_v),
      stringsAsFactors = FALSE
    )
    auc_summary[[length(auc_summary) + 1]] <- data.frame(
      Cohort = coh$id,
      Gene   = g,
      AUC    = round(auc_v, 4),
      CI_low = round(ci_v[1], 4),
      CI_high = round(ci_v[3], 4),
      stringsAsFactors = FALSE
    )
  }
}

roc_df <- dplyr::bind_rows(roc_rows)
roc_df$gene <- factor(roc_df$gene, levels = core_genes)
auc_df <- dplyr::bind_rows(auc_summary)
write.csv(auc_df, "results/03_candidates/04_core7_ROC_AUC_with_95CI.csv", row.names = FALSE)

# ---- 2. Plot 4-Panel ROC Figure ----------------------------------------------
p_roc <- ggplot(roc_df, aes(x = fpr, y = tpr, color = gene)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.5) +
  geom_path(linewidth = 0.9, alpha = 0.92) +
  scale_color_manual(values = gene_colors) +
  facet_wrap(~ cohort, ncol = 2) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw(base_size = 11) +
  labs(
    title    = "HepatoCardio-CCM: 4-Cohort Diagnostic ROC Validation of Core Targets",
    subtitle = "Core 5 (LUM, ASPN, MFAP4, CTSK, CCL5) + Complements (STEAP3, LTBP2)",
    x        = "1 - Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    color    = "Gene"
  ) +
  theme(
    legend.position = "bottom",
    strip.text      = element_text(face = "bold", size = 10),
    plot.title      = element_text(face = "bold")
  )

ggsave("figures/Fig_Step3A_ROC_4cohorts_core7.png", p_roc, width = 9.5, height = 8.8, dpi = 300)

# ---- 3. Plot Top 15 Candidate Cross-Cohort AUC Heatmap -----------------------
cand <- read.csv("results/03_candidates/00_candidate_genes_integrated.csv")
top15 <- head(cand, 15)

hm_df <- top15 %>%
  select(gene, GSE14323 = AUC_GSE14323, GSE25097 = AUC_GSE25097,
         GSE57338 = AUC_GSE57338, GSE116250 = AUC_GSE116250, Mean = Mean_AUC_4cohorts) %>%
  pivot_longer(-gene, names_to = "Cohort", values_to = "AUC") %>%
  mutate(
    gene   = factor(gene, levels = rev(top15$gene)),
    Cohort = factor(Cohort, levels = c("GSE14323", "GSE25097", "GSE57338", "GSE116250", "Mean"))
  )

p_hm <- ggplot(hm_df, aes(x = Cohort, y = gene, fill = AUC)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", AUC)), size = 3.3, color = "black") +
  scale_fill_gradient2(low = "#EDF2F7", mid = "#F6AD55", high = "#C0392B", midpoint = 0.85, limits = c(0.70, 1.00)) +
  theme_minimal(base_size = 11) +
  labs(
    title = "Top 15 HepatoCardio-CCM Candidates: Cross-Organ Diagnostic AUC",
    x = NULL, y = NULL, fill = "ROC AUC"
  ) +
  theme(
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold"),
    panel.grid  = element_blank()
  )

ggsave("figures/Fig_Step3B_Top15_AUC_heatmap.png", p_hm, width = 7.2, height = 6.5, dpi = 300)
message("[Done] Saved figures/Fig_Step3A_ROC_4cohorts_core7.png and Fig_Step3B_Top15_AUC_heatmap.png!")
