#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 3:
#   Gene-Level cis-eQTL MR (eQTLGen -> Heart Failure & Cirrhosis)
#   + 4-Cohort Diagnostic ROC AUC + Non-Ischemic DCM Sensitivity Integration
#
# Inputs (already generated in Steps 1 & 2):
#   - results/01_deg/HepatoCardio_shared_DEGs.csv (35 shared genes)
#   - data/raw/bulk/GSE116250/GSE116250_rpkm.txt.gz (Symbol -> Ensembl ID map)
#   - data/processed/GSE*_clean.rds (4 cleaned expression matrices)
#   - results/01_deg/GSE*_Heart_DCM_sensitivity_deg_all.csv
#   - data/raw/gwas/GCST90319877.h.tsv.gz (local Cirrhosis GWAS)
#   - OpenGWAS: eqtl-a-ENSG* & ebi-a-GCST009541 (Heart Failure)
#
# Usage (from HepatoCardio-CCM/ working directory):
#   source("04_eqtl_mr_and_validation.R")
# ==============================================================================

options(stringsAsFactors = FALSE, timeout = 600)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(pROC)
  library(ieugwasr)
  library(TwoSampleMR)
})

# ---- 0. Auto-Configure System Proxy & Verify OpenGWAS JWT --------------------
px <- tryCatch(curl::ie_get_proxy_for_url("https://api.opengwas.io"), error = function(e) "")
if (!is.null(px) && nzchar(px) && !grepl("^DIRECT$", px, ignore.case = TRUE)) {
  px <- trimws(strsplit(sub("^PROXY\\s+", "", px), ";")[[1]][1])
  px <- paste0("http://", sub("^https?://", "", px))
  Sys.setenv(http_proxy = px, https_proxy = px)
  message("[Proxy] Using system proxy: ", px)
}

if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) {
  stop("OPENGWAS_JWT not found in environment! Restart R or set Sys.setenv(OPENGWAS_JWT=...).")
}

dir.create("results/03_candidates", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Load 35 Shared DEGs & Map HGNC Symbol -> Ensembl ID ------------------
shared_df <- read.csv("results/01_deg/HepatoCardio_shared_DEGs.csv")
genes_35  <- shared_df$gene
message(sprintf("[Init] Loaded %d shared liver-heart DEGs.", length(genes_35)))

# Extract Symbol -> Ensembl ID offline from GSE116250_rpkm.txt.gz (cols 1 & 2)
rpkm_map <- data.table::fread(
  "data/raw/bulk/GSE116250/GSE116250_rpkm.txt.gz",
  select = c("Gene", "Common_name"),
  data.table = FALSE
)
rpkm_map$ensembl_id <- sub("\\..*$", "", trimws(rpkm_map$Gene))
rpkm_map$symbol     <- trimws(rpkm_map$Common_name)
rpkm_map <- rpkm_map[!duplicated(rpkm_map$symbol) & grepl("^ENSG", rpkm_map$ensembl_id), ]

shared_df$ensembl_id <- rpkm_map$ensembl_id[match(shared_df$gene, rpkm_map$symbol)]
shared_df$eqtl_id    <- ifelse(!is.na(shared_df$ensembl_id),
                               paste0("eqtl-a-", shared_df$ensembl_id), NA_character_)
message(sprintf("[Map] Mapped %d / %d shared genes to Ensembl IDs.",
                sum(!is.na(shared_df$ensembl_id)), nrow(shared_df)))

# ---- 2. Non-Ischemic DCM Sensitivity Check (GSE57338 & GSE116250) ------------
dcm_57338  <- read.csv("results/01_deg/GSE57338_Heart_DCM_sensitivity_deg_all.csv")
dcm_116250 <- read.csv("results/01_deg/GSE116250_Heart_DCM_sensitivity_deg_all.csv")

shared_df <- shared_df %>%
  left_join(dcm_57338 %>% select(gene, logFC_DCM_57338 = logFC, padj_DCM_57338 = adj.P.Val, dir_DCM_57338 = direction), by = "gene") %>%
  left_join(dcm_116250 %>% select(gene, logFC_DCM_116250 = logFC, padj_DCM_116250 = adj.P.Val, dir_DCM_116250 = direction), by = "gene") %>%
  mutate(
    DCM_both_sig = (dir_DCM_57338 != "NS") & (dir_DCM_116250 != "NS") & (dir_DCM_57338 == heart_dir) & (dir_DCM_116250 == heart_dir)
  )
message(sprintf("[DCM] %d / %d shared genes confirmed in BOTH non-ischemic DCM cohorts.",
                sum(shared_df$DCM_both_sig, na.rm = TRUE), nrow(shared_df)))

# ---- 3. 4-Cohort Single-Gene Diagnostic ROC AUC Validation -------------------
message("\n[ROC] Computing 4-cohort diagnostic ROC AUCs for 35 shared genes ...")
cohort_files <- list(
  GSE14323  = "data/processed/GSE14323_clean.rds",
  GSE25097  = "data/processed/GSE25097_clean.rds",
  GSE57338  = "data/processed/GSE57338_clean.rds",
  GSE116250 = "data/processed/GSE116250_clean.rds"
)

calc_cohort_auc <- function(rds_path, gene_list) {
  obj <- readRDS(rds_path)
  mat <- obj$expr
  y   <- factor(obj$group, levels = c("Control", "Disease"))
  vapply(gene_list, function(g) {
    if (!(g %in% rownames(mat))) return(NA_real_)
    vals <- as.numeric(mat[g, ])
    ok   <- is.finite(vals)
    if (sum(ok) < 6 || length(unique(y[ok])) < 2) return(NA_real_)
    tryCatch(as.numeric(pROC::auc(pROC::roc(y[ok], vals[ok], quiet = TRUE, direction = "auto"))),
             error = function(e) NA_real_)
  }, numeric(1))
}

for (cname in names(cohort_files)) {
  shared_df[[paste0("AUC_", cname)]] <- round(calc_cohort_auc(cohort_files[[cname]], genes_35), 4)
}
shared_df$Mean_AUC_Liver <- round((shared_df$AUC_GSE14323 + shared_df$AUC_GSE25097) / 2, 4)
shared_df$Mean_AUC_Heart <- round((shared_df$AUC_GSE57338 + shared_df$AUC_GSE116250) / 2, 4)
shared_df$Mean_AUC_4cohorts <- round(
  rowMeans(shared_df[, c("AUC_GSE14323", "AUC_GSE25097", "AUC_GSE57338", "AUC_GSE116250")], na.rm = TRUE), 4
)

# ---- 4. Extract cis-eQTL Instruments (eQTLGen on OpenGWAS) -------------------
message("\n[eQTL] Querying eQTLGen cis-eQTL instruments on OpenGWAS (35 genes) ...")
eqtl_exp_list <- list()

for (i in seq_len(nrow(shared_df))) {
  g   <- shared_df$gene[i]
  eid <- shared_df$eqtl_id[i]
  if (is.na(eid)) next

  Sys.sleep(0.25)
  iv <- tryCatch(
    TwoSampleMR::extract_instruments(
      outcomes = eid,
      p1       = 5e-8,
      clump    = TRUE,
      r2       = 0.001,
      kb       = 10000
    ),
    error = function(e) NULL
  )
  if (!is.null(iv) && is.data.frame(iv) && nrow(iv) > 0) {
    iv$F_stat <- (iv$beta.exposure / iv$se.exposure)^2
    iv <- iv[is.finite(iv$F_stat) & iv$F_stat > 10, , drop = FALSE]
    if (nrow(iv) > 0) {
      iv$gene <- g
      iv$exposure <- g
      eqtl_exp_list[[g]] <- iv
      message(sprintf("  [%2d/35] %-10s (%s): %d IV(s), mean F = %.1f",
                      i, g, eid, nrow(iv), mean(iv$F_stat)))
    } else {
      message(sprintf("  [%2d/35] %-10s: 0 IVs with F > 10", i, g))
    }
  } else {
    message(sprintf("  [%2d/35] %-10s: no eQTLGen cis-eQTL IV at p < 5e-8", i, g))
  }
}

if (length(eqtl_exp_list) == 0) {
  stop("No eQTLGen instruments were returned for any of the 35 genes. Check OpenGWAS connectivity.")
}

all_eqtl_exp <- dplyr::bind_rows(eqtl_exp_list)
all_eqtl_snps <- unique(all_eqtl_exp$SNP)
write.csv(all_eqtl_exp, "results/03_candidates/01_eQTLGen_instruments_all.csv", row.names = FALSE)
message(sprintf("[eQTL] Total: %d genes with instruments, %d unique SNPs.",
                length(eqtl_exp_list), length(all_eqtl_snps)))

# Helper: Run per-gene MR (Wald ratio if 1 SNP, IVW if >= 2 SNPs)
run_gene_mr_batch <- function(exp_df, out_df, outcome_tag) {
  dat_h <- TwoSampleMR::harmonise_data(exposure_dat = exp_df, outcome_dat = out_df, action = 2)
  dat_h <- dat_h[dat_h$mr_keep, , drop = FALSE]
  if (nrow(dat_h) == 0) return(data.frame())

  res_list <- list()
  for (g in unique(dat_h$exposure)) {
    sub_d <- dat_h[dat_h$exposure == g, , drop = FALSE]
    m_list <- if (nrow(sub_d) == 1) "mr_wald_ratio" else c("mr_ivw", "mr_weighted_median", "mr_egger_regression")
    mr_g <- tryCatch(TwoSampleMR::mr(sub_d, method_list = m_list), error = function(e) NULL)
    if (!is.null(mr_g) && nrow(mr_g) > 0) {
      mr_g <- TwoSampleMR::generate_odds_ratios(mr_g)
      mr_g$gene <- g
      mr_g$outcome_tag <- outcome_tag
      res_list[[g]] <- mr_g
    }
  }
  dplyr::bind_rows(res_list)
}

# ---- 5. cis-eQTL MR Outcome 1: Heart Failure (ebi-a-GCST009541) --------------
message("\n[MR-HF] Extracting outcome SNPs from ebi-a-GCST009541 (Heart Failure) ...")
out_hf_eqtl <- TwoSampleMR::extract_outcome_data(
  snps     = all_eqtl_snps,
  outcomes = "ebi-a-GCST009541",
  proxies  = TRUE
)
out_hf_eqtl$outcome <- "Heart Failure (ebi-a-GCST009541)"

mr_hf_all <- run_gene_mr_batch(all_eqtl_exp, out_hf_eqtl, "Heart_Failure")
write.csv(mr_hf_all, "results/03_candidates/02_eQTL_MR_HeartFailure_allmethods.csv", row.names = FALSE)

mr_hf_primary <- mr_hf_all %>%
  filter(method %in% c("Wald ratio", "Inverse variance weighted")) %>%
  mutate(HF_FDR = p.adjust(pval, method = "BH")) %>%
  select(gene, eQTL_HF_nsnp = nsnp, eQTL_HF_method = method,
         eQTL_HF_b = b, eQTL_HF_OR = or, eQTL_HF_LCI = or_lci95, eQTL_HF_UCI = or_uci95,
         eQTL_HF_pval = pval, eQTL_HF_FDR = HF_FDR)

# ---- 6. cis-eQTL MR Outcome 2: Liver Cirrhosis (Local GCST90319877) ----------
message("\n[MR-Cirrhosis] Matching eQTL SNPs in local GCST90319877.h.tsv.gz (~20-30 sec) ...")
cirr_dt <- data.table::fread(
  "data/raw/gwas/GCST90319877.h.tsv.gz",
  select = c("rsid", "effect_allele", "other_allele", "beta", "standard_error",
             "effect_allele_frequency", "p_value", "samplesize")
)
cirr_sub <- as.data.frame(cirr_dt[rsid %in% all_eqtl_snps])
cirr_sub <- cirr_sub[!duplicated(cirr_sub$rsid), , drop = FALSE]
message(sprintf("[MR-Cirrhosis] Matched %d / %d eQTL SNPs in local GCST90319877.",
                nrow(cirr_sub), length(all_eqtl_snps)))

mr_cirr_primary <- data.frame(gene = character(0))
if (nrow(cirr_sub) > 0) {
  out_cirr_eqtl <- TwoSampleMR::format_data(
    cirr_sub,
    type              = "outcome",
    snp_col           = "rsid",
    beta_col          = "beta",
    se_col            = "standard_error",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    eaf_col           = "effect_allele_frequency",
    pval_col          = "p_value",
    samplesize_col    = "samplesize"
  )
  out_cirr_eqtl$outcome    <- "Liver Cirrhosis (GCST90319877)"
  out_cirr_eqtl$id.outcome <- "GCST90319877"

  mr_cirr_all <- run_gene_mr_batch(all_eqtl_exp, out_cirr_eqtl, "Cirrhosis")
  write.csv(mr_cirr_all, "results/03_candidates/03_eQTL_MR_Cirrhosis_allmethods.csv", row.names = FALSE)

  mr_cirr_primary <- mr_cirr_all %>%
    filter(method %in% c("Wald ratio", "Inverse variance weighted")) %>%
    mutate(Cirr_FDR = p.adjust(pval, method = "BH")) %>%
    select(gene, eQTL_Cirr_nsnp = nsnp, eQTL_Cirr_method = method,
           eQTL_Cirr_b = b, eQTL_Cirr_OR = or, eQTL_Cirr_LCI = or_lci95, eQTL_Cirr_UCI = or_uci95,
           eQTL_Cirr_pval = pval, eQTL_Cirr_FDR = Cirr_FDR)
}

# ---- 7. Integrate & Rank All 35 Candidate Genes ------------------------------
final_df <- shared_df %>%
  left_join(mr_hf_primary, by = "gene") %>%
  left_join(mr_cirr_primary, by = "gene") %>%
  mutate(
    eQTL_HF_sig   = !is.na(eQTL_HF_pval)   & eQTL_HF_pval   < 0.05,
    eQTL_Cirr_sig = !is.na(eQTL_Cirr_pval) & eQTL_Cirr_pval < 0.05,
    eQTL_HF_dir_match = ifelse(
      is.na(eQTL_HF_b), NA,
      (heart_dir == "Up" & eQTL_HF_b > 0) | (heart_dir == "Down" & eQTL_HF_b < 0)
    ),
    eQTL_Cirr_dir_match = ifelse(
      is.na(eQTL_Cirr_b), NA,
      (liver_dir == "Up" & eQTL_Cirr_b > 0) | (liver_dir == "Down" & eQTL_Cirr_b < 0)
    ),
    # Transparent multi-evidence priority score (0 to 10)
    Priority_Score =
      ifelse(cross_organ_pattern %in% c("Concordant_Up", "Concordant_Down"), 2, 0) +
      ifelse(isTRUE(DCM_both_sig) | (!is.na(DCM_both_sig) & DCM_both_sig), 1, 0) +
      ifelse(!is.na(Mean_AUC_4cohorts) & Mean_AUC_4cohorts >= 0.85, 2,
             ifelse(!is.na(Mean_AUC_4cohorts) & Mean_AUC_4cohorts >= 0.80, 1, 0)) +
      ifelse(eQTL_HF_sig & isTRUE(eQTL_HF_dir_match), 3,
             ifelse(eQTL_HF_sig, 1.5, 0)) +
      ifelse(eQTL_Cirr_sig & isTRUE(eQTL_Cirr_dir_match), 2,
             ifelse(eQTL_Cirr_sig, 1, 0))
  ) %>%
  arrange(desc(Priority_Score), desc(Mean_AUC_4cohorts), desc(mean_abs_logFC))

out_csv <- "results/03_candidates/00_candidate_genes_integrated.csv"
write.csv(final_df, out_csv, row.names = FALSE, fileEncoding = "UTF-8")

message("\n================ Top 15 Integrated Candidate Genes ================")
print(
  final_df %>%
    select(gene, cross_organ_pattern, DCM_both_sig, Mean_AUC_4cohorts,
           eQTL_HF_OR, eQTL_HF_pval, eQTL_Cirr_OR, eQTL_Cirr_pval, Priority_Score) %>%
    head(15)
)
message("\n[Done] Step 3 finished! Please upload results/03_candidates/00_candidate_genes_integrated.csv back to continue.")
