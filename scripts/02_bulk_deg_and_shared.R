#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 1b:
#   Exact Group Filtering + Parallel Liver/Heart limma DEG + Shared DEG Extraction
#
# Verified Sample Filtering (from *_pheno_preview.csv):
#   1. GSE14323 (Liver, GPL571 only; excludes GPL96, HCC, cirrhosisHCC):
#        Cirrhosis (n = 41) vs Normal (n = 19)
#   2. GSE25097 (Liver, GPL10687; excludes tumor liver & non_tumor liver):
#        Cirrhosis (n = 40) vs Healthy (n = 6)
#   3. GSE57338 (Heart, GPL11532):
#        Heart Failure (n = 177: 82 DCM + 95 ICM) vs Non-Failing (n = 136)
#        [+ Sensitivity: DCM (n = 82) vs Non-Failing (n = 136)]
#   4. GSE116250 (Heart, GPL16791 RNA-seq RPKM):
#        Heart Failure (n = 50: 37 DCM + 13 ICM) vs Non-Failing (n = 14)
#        [+ Sensitivity: DCM (n = 37) vs Non-Failing (n = 14)]
#
# Usage (from HepatoCardio-CCM/ working directory):
#   source("02_bulk_deg_and_shared.R")
# ==============================================================================

options(stringsAsFactors = FALSE, timeout = 600, download.file.method = "libcurl")
Sys.setenv(VROOM_CONNECTION_SIZE = 500072)

suppressPackageStartupMessages({
  library(Biobase)
  library(GEOquery)
  library(limma)
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

dir.create("data/raw/bulk/GPL", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/01_deg", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# ---- Parameters --------------------------------------------------------------
FDR_CUTOFF   <- 0.05
LOGFC_CUTOFF <- 0.5   # Primary threshold (FC >= ~1.41); full tables also saved

# ---- Helper 1: Clean Gene Symbol Extraction from GPL Table -------------------
extract_symbol_from_gpl <- function(gpl_id) {
  message(sprintf("[GPL] Loading platform annotation: %s ...", gpl_id))
  gpl_obj <- tryCatch(
    GEOquery::getGEO(gpl_id, destdir = "data/raw/bulk/GPL"),
    error = function(e) {
      stop(sprintf(
        "Failed to download %s (%s). Please download %s.soft.gz manually into data/raw/bulk/GPL/ and re-run.",
        gpl_id, e$message, gpl_id
      ))
    }
  )
  tbl <- GEOquery::Table(gpl_obj)
  cn  <- colnames(tbl)

  id_col <- intersect(c("ID", "ID_REF", "SPOT_ID"), cn)[1]
  if (is.na(id_col)) id_col <- cn[1]

  # Priority order for symbol column
  sym_candidates <- c("Gene Symbol", "GENE_SYMBOL", "Symbol", "SYMBOL",
                      "gene_symbol", "genesymbol", "Gene.Symbol", "gene_assignment")
  sym_col <- sym_candidates[sym_candidates %in% cn][1]
  if (is.na(sym_col)) {
    sym_col <- grep("symbol|gene_assignment", cn, ignore.case = TRUE, value = TRUE)[1]
  }
  if (is.na(sym_col)) {
    stop(sprintf("Could not locate a gene symbol column in %s. Columns: %s",
                 gpl_id, paste(cn, collapse = ", ")))
  }

  raw_sym <- as.character(tbl[[sym_col]])
  if (tolower(sym_col) == "gene_assignment") {
    # Affymetrix HuGene ST format: "NM_001234 // SYMBOL // description // ..."
    parse_affx <- function(x) {
      if (is.na(x) || x == "" || x == "---") return(NA_character_)
      first_entry <- strsplit(x, " /// ", fixed = TRUE)[[1]][1]
      parts <- trimws(strsplit(first_entry, "//", fixed = TRUE)[[1]])
      if (length(parts) >= 2 && nzchar(parts[2]) && parts[2] != "---") parts[2] else NA_character_
    }
    clean_sym <- vapply(raw_sym, parse_affx, character(1), USE.NAMES = FALSE)
  } else {
    # Take first symbol if multiple probes map with " /// " or ";" or ","
    clean_sym <- trimws(sub("(\\s*///.*|;.*|,.*)$", "", raw_sym))
    clean_sym[clean_sym %in% c("", "---", "NA", "N/A", "null")] <- NA_character_
  }

  annot <- data.frame(
    probe_id = as.character(tbl[[id_col]]),
    symbol   = clean_sym,
    stringsAsFactors = FALSE
  )
  annot <- annot[!is.na(annot$symbol) & nzchar(annot$symbol), , drop = FALSE]
  annot <- annot[!duplicated(annot$probe_id), , drop = FALSE]
  message(sprintf("[GPL] %s: %d mapped probes -> %d unique symbols (col: %s)",
                  gpl_id, nrow(annot), length(unique(annot$symbol)), sym_col))
  return(annot)
}

# ---- Helper 2: Auto-Log2 Check & Collapse Probes to Unique Gene Symbols ------
prepare_gene_matrix <- function(expr_mat, annot_df, cohort_name) {
  expr_mat <- as.matrix(expr_mat)
  storage.mode(expr_mat) <- "numeric"

  # GEO2R standard heuristic to detect linear vs log2 scale
  qx <- as.numeric(quantile(expr_mat, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
  needs_log2 <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
  message(sprintf("[%s] Value range: min=%.2f, med=%.2f, q99=%.2f, max=%.2f | needs_log2=%s",
                  cohort_name, qx[1], qx[3], qx[5], qx[6], needs_log2))
  if (needs_log2) {
    expr_mat[expr_mat < 0] <- 0
    expr_mat <- log2(expr_mat + 1)
  }

  common_probes <- intersect(rownames(expr_mat), annot_df$probe_id)
  if (length(common_probes) < 1000) {
    stop(sprintf("[%s] Too few probes matched GPL (%d). Check probe IDs.", cohort_name, length(common_probes)))
  }

  expr_sub <- expr_mat[common_probes, , drop = FALSE]
  sym_vec  <- annot_df$symbol[match(common_probes, annot_df$probe_id)]

  # Collapse multiple probes per gene by keeping the probe with highest mean expression
  probe_means <- rowMeans(expr_sub, na.rm = TRUE)
  ord <- order(probe_means, decreasing = TRUE)
  expr_ord <- expr_sub[ord, , drop = FALSE]
  sym_ord  <- sym_vec[ord]
  keep_idx <- !duplicated(sym_ord)

  gene_mat <- expr_ord[keep_idx, , drop = FALSE]
  rownames(gene_mat) <- sym_ord[keep_idx]
  message(sprintf("[%s] Collapsed to %d unique genes x %d samples.",
                  cohort_name, nrow(gene_mat), ncol(gene_mat)))
  return(gene_mat)
}

# ---- Helper 3: Uniform limma-trend (robust) Differential Expression ----------
run_limma_deg <- function(expr_mat, group_vec, cohort_name, out_prefix) {
  group_fac <- factor(group_vec, levels = c("Control", "Disease"))
  design <- model.matrix(~ 0 + group_fac)
  colnames(design) <- c("Control", "Disease")

  fit  <- limma::lmFit(expr_mat, design)
  cont <- limma::makeContrasts(Disease - Control, levels = design)
  fit2 <- limma::contrasts.fit(fit, cont)
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

  res <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "P")
  res$gene <- rownames(res)
  res <- res[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
  rownames(res) <- NULL

  res$direction <- ifelse(
    res$adj.P.Val < FDR_CUTOFF & res$logFC >= LOGFC_CUTOFF,  "Up",
    ifelse(res$adj.P.Val < FDR_CUTOFF & res$logFC <= -LOGFC_CUTOFF, "Down", "NS")
  )

  write.csv(res, file.path("results/01_deg", paste0(out_prefix, "_deg_all.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
  sig <- res[res$direction != "NS", , drop = FALSE]
  write.csv(sig, file.path("results/01_deg", paste0(out_prefix, "_deg_sig.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")

  message(sprintf("[%s] limma done: %d genes tested | Up=%d, Down=%d (FDR<%.2f, |logFC|>=%.2f)",
                  cohort_name, nrow(res),
                  sum(res$direction == "Up"), sum(res$direction == "Down"),
                  FDR_CUTOFF, LOGFC_CUTOFF))
  return(res)
}

# ==============================================================================
# COHORT 1: GSE14323 (Liver, GPL571: Cirrhosis n=41 vs Normal n=19)
# ==============================================================================
message("\n================ [1/4] GSE14323 (Liver) ================")
gset_14323 <- readRDS("data/raw/bulk/GSE14323/GSE14323_gset_list.rds")
# Select GPL571 object explicitly
idx_571 <- which(vapply(gset_14323, function(x) unique(as.character(pData(x)$platform_id))[1] == "GPL571", logical(1)))
eset_14323 <- gset_14323[[idx_571[1]]]
pd_14323 <- pData(eset_14323)

tissue_14323 <- trimws(as.character(pd_14323[["Tissue:ch1"]]))
keep_14323   <- tissue_14323 %in% c("cirrhosis", "Normal")
pd_14323_sub <- pd_14323[keep_14323, , drop = FALSE]
grp_14323    <- ifelse(tissue_14323[keep_14323] == "cirrhosis", "Disease", "Control")
message("GSE14323 filtered groups: ", paste(names(table(grp_14323)), table(grp_14323), sep = "=", collapse = ", "))

annot_571 <- extract_symbol_from_gpl("GPL571")
mat_14323 <- prepare_gene_matrix(exprs(eset_14323)[, rownames(pd_14323_sub), drop = FALSE],
                                 annot_571, "GSE14323")
saveRDS(list(expr = mat_14323, group = grp_14323, pheno = pd_14323_sub),
        "data/processed/GSE14323_clean.rds")
deg_14323 <- run_limma_deg(mat_14323, grp_14323, "GSE14323_Liver", "GSE14323_Liver")

# ==============================================================================
# COHORT 2: GSE25097 (Liver, GPL10687: Cirrhotic n=40 vs Healthy n=6)
# ==============================================================================
message("\n================ [2/4] GSE25097 (Liver) ================")
eset_25097 <- readRDS("data/raw/bulk/GSE25097/GSE25097_gset_list.rds")[[1]]
pd_25097   <- pData(eset_25097)

tissue_25097 <- trimws(as.character(pd_25097[["tissue:ch1"]]))
keep_25097   <- tissue_25097 %in% c("cirrhotic liver", "healthy liver")
pd_25097_sub <- pd_25097[keep_25097, , drop = FALSE]
grp_25097    <- ifelse(tissue_25097[keep_25097] == "cirrhotic liver", "Disease", "Control")
message("GSE25097 filtered groups: ", paste(names(table(grp_25097)), table(grp_25097), sep = "=", collapse = ", "))

annot_10687 <- extract_symbol_from_gpl("GPL10687")
mat_25097   <- prepare_gene_matrix(exprs(eset_25097)[, rownames(pd_25097_sub), drop = FALSE],
                                   annot_10687, "GSE25097")
saveRDS(list(expr = mat_25097, group = grp_25097, pheno = pd_25097_sub),
        "data/processed/GSE25097_clean.rds")
deg_25097 <- run_limma_deg(mat_25097, grp_25097, "GSE25097_Liver", "GSE25097_Liver")

# ==============================================================================
# COHORT 3: GSE57338 (Heart, GPL11532: HF n=177 vs Non-Failing n=136)
# ==============================================================================
message("\n================ [3/4] GSE57338 (Heart) ================")
eset_57338 <- readRDS("data/raw/bulk/GSE57338/GSE57338_gset_list.rds")[[1]]
pd_57338   <- pData(eset_57338)

status_57338 <- trimws(as.character(pd_57338[["disease status:ch1"]]))
keep_57338   <- status_57338 %in% c("non-failing", "ischemic", "idiopathic dilated CMP")
pd_57338_sub <- pd_57338[keep_57338, , drop = FALSE]
grp_57338    <- ifelse(status_57338[keep_57338] == "non-failing", "Control", "Disease")
message("GSE57338 filtered groups: ", paste(names(table(grp_57338)), table(grp_57338), sep = "=", collapse = ", "))

annot_11532 <- extract_symbol_from_gpl("GPL11532")
mat_57338   <- prepare_gene_matrix(exprs(eset_57338)[, rownames(pd_57338_sub), drop = FALSE],
                                   annot_11532, "GSE57338")
saveRDS(list(expr = mat_57338, group = grp_57338, pheno = pd_57338_sub),
        "data/processed/GSE57338_clean.rds")
deg_57338 <- run_limma_deg(mat_57338, grp_57338, "GSE57338_Heart_HF", "GSE57338_Heart_HF")

# Sensitivity check: non-ischemic DCM (n=82) vs Non-Failing (n=136)
keep_57338_dcm <- status_57338[keep_57338] %in% c("non-failing", "idiopathic dilated CMP")
grp_57338_dcm  <- ifelse(status_57338[keep_57338][keep_57338_dcm] == "non-failing", "Control", "Disease")
deg_57338_dcm  <- run_limma_deg(mat_57338[, keep_57338_dcm, drop = FALSE], grp_57338_dcm,
                                "GSE57338_Heart_DCM", "GSE57338_Heart_DCM_sensitivity")

# ==============================================================================
# COHORT 4: GSE116250 (Heart RNA-seq RPKM: HF n=50 vs Non-Failing n=14)
# ==============================================================================
message("\n================ [4/4] GSE116250 (Heart RNA-seq) ================")
eset_116250 <- readRDS("data/raw/bulk/GSE116250/GSE116250_gset_list.rds")[[1]]
pd_116250   <- pData(eset_116250)

rpkm_file <- "data/raw/bulk/GSE116250/GSE116250_rpkm.txt.gz"
if (!file.exists(rpkm_file)) stop("Missing file: ", rpkm_file)

rpkm_dt <- data.table::fread(rpkm_file, data.table = FALSE)
message(sprintf("[GSE116250] Raw RPKM table: %d rows x %d cols. First 5 cols: %s",
                nrow(rpkm_dt), ncol(rpkm_dt), paste(head(colnames(rpkm_dt), 5), collapse = ", ")))

# Identify gene symbol column (typically 'Gene' or 'Symbol' or col 2 after Ensembl ID)
sym_col_116 <- intersect(c("Gene", "Symbol", "SYMBOL", "gene_name", "external_gene_name", "HGNC"), colnames(rpkm_dt))[1]
if (is.na(sym_col_116)) {
  # Fallback: first non-Ensembl character column
  char_cols <- which(vapply(rpkm_dt, is.character, logical(1)))
  sym_col_116 <- colnames(rpkm_dt)[tail(char_cols, 1)]
}
message("[GSE116250] Using gene symbol column: ", sym_col_116)

# Align RPKM sample columns to phenotype (match by title or geo_accession)
pd_titles <- trimws(as.character(pd_116250$title))
pd_gsms   <- trimws(as.character(pd_116250$geo_accession))
rc_cols   <- trimws(colnames(rpkm_dt))

if (sum(rc_cols %in% pd_titles) >= 50) {
  matched_samples <- intersect(pd_titles, rc_cols)
  pd_116250_sub   <- pd_116250[match(matched_samples, pd_titles), , drop = FALSE]
  sample_col_idx  <- match(matched_samples, rc_cols)
} else if (sum(rc_cols %in% pd_gsms) >= 50) {
  matched_samples <- intersect(pd_gsms, rc_cols)
  pd_116250_sub   <- pd_116250[match(matched_samples, pd_gsms), , drop = FALSE]
  sample_col_idx  <- match(matched_samples, rc_cols)
} else {
  stop("Could not align GSE116250 RPKM column names to pData title or geo_accession. Columns: ",
       paste(head(rc_cols, 10), collapse = ", "))
}

rpkm_mat <- as.matrix(rpkm_dt[, sample_col_idx, drop = FALSE])
storage.mode(rpkm_mat) <- "numeric"
colnames(rpkm_mat) <- pd_116250_sub$geo_accession

# Clean known sentinel outliers (e.g., 999999999 in GSE116250 MYH7) & low-expressed genes
n_sentinel <- sum(rpkm_mat >= 1e8, na.rm = TRUE)
if (n_sentinel > 0) {
  message(sprintf("[GSE116250] Flagged %d extreme sentinel value(s) (>= 1e8); setting to NA.", n_sentinel))
  rpkm_mat[rpkm_mat >= 1e8] <- NA_real_
}

gene_syms <- trimws(as.character(rpkm_dt[[sym_col_116]]))
valid_row <- !is.na(gene_syms) & nzchar(gene_syms) & (rowMeans(rpkm_mat > 1, na.rm = TRUE) >= 0.2)
rpkm_mat  <- rpkm_mat[valid_row, , drop = FALSE]
gene_syms <- gene_syms[valid_row]

# Collapse duplicate symbols by highest mean RPKM, then log2(RPKM + 1)
ord_116  <- order(rowMeans(rpkm_mat, na.rm = TRUE), decreasing = TRUE)
rpkm_mat <- rpkm_mat[ord_116, , drop = FALSE]
gene_syms <- gene_syms[ord_116]
keep_sym <- !duplicated(gene_syms)
mat_116250 <- log2(rpkm_mat[keep_sym, , drop = FALSE] + 1)
rownames(mat_116250) <- gene_syms[keep_sym]

dis_116250 <- trimws(as.character(pd_116250_sub[["disease:ch1"]]))
grp_116250 <- ifelse(dis_116250 == "non-failing", "Control", "Disease")
message("GSE116250 filtered groups: ", paste(names(table(grp_116250)), table(grp_116250), sep = "=", collapse = ", "))

saveRDS(list(expr = mat_116250, group = grp_116250, pheno = pd_116250_sub),
        "data/processed/GSE116250_clean.rds")
deg_116250 <- run_limma_deg(mat_116250, grp_116250, "GSE116250_Heart_HF", "GSE116250_Heart_HF")

# Sensitivity check: non-ischemic DCM (n=37) vs Non-Failing (n=14)
keep_116_dcm <- dis_116250 %in% c("non-failing", "dilated cardiomyopathy")
grp_116_dcm  <- ifelse(dis_116250[keep_116_dcm] == "non-failing", "Control", "Disease")
deg_116250_dcm <- run_limma_deg(mat_116250[, keep_116_dcm, drop = FALSE], grp_116_dcm,
                                "GSE116250_Heart_DCM", "GSE116250_Heart_DCM_sensitivity")

# ==============================================================================
# SHARED DEG EXTRACTION: LIVER CONSENSUS x HEART CONSENSUS
# ==============================================================================
message("\n================ [Shared DEGs] Liver x Heart ================")

# 1. Liver consensus (consistent direction in BOTH GSE14323 & GSE25097)
liver_merge <- inner_join(
  deg_14323 %>% select(gene, logFC_GSE14323 = logFC, padj_GSE14323 = adj.P.Val, dir_GSE14323 = direction),
  deg_25097 %>% select(gene, logFC_GSE25097 = logFC, padj_GSE25097 = adj.P.Val, dir_GSE25097 = direction),
  by = "gene"
) %>%
  filter(dir_GSE14323 != "NS", dir_GSE14323 == dir_GSE25097) %>%
  mutate(liver_dir = dir_GSE14323,
         liver_mean_logFC = (logFC_GSE14323 + logFC_GSE25097) / 2)

# 2. Heart consensus (consistent direction in BOTH GSE57338 & GSE116250)
heart_merge <- inner_join(
  deg_57338 %>% select(gene, logFC_GSE57338 = logFC, padj_GSE57338 = adj.P.Val, dir_GSE57338 = direction),
  deg_116250 %>% select(gene, logFC_GSE116250 = logFC, padj_GSE116250 = adj.P.Val, dir_GSE116250 = direction),
  by = "gene"
) %>%
  filter(dir_GSE57338 != "NS", dir_GSE57338 == dir_GSE116250) %>%
  mutate(heart_dir = dir_GSE57338,
         heart_mean_logFC = (logFC_GSE57338 + logFC_GSE116250) / 2)

# 3. Cross-organ shared DEGs (4-cohort intersection)
shared_4 <- inner_join(liver_merge, heart_merge, by = "gene") %>%
  mutate(
    cross_organ_pattern = case_when(
      liver_dir == "Up"   & heart_dir == "Up"   ~ "Concordant_Up",
      liver_dir == "Down" & heart_dir == "Down" ~ "Concordant_Down",
      TRUE                                      ~ "Discordant_Organ"
    ),
    mean_abs_logFC = (abs(liver_mean_logFC) + abs(heart_mean_logFC)) / 2
  ) %>%
  arrange(cross_organ_pattern, desc(mean_abs_logFC))

write.csv(liver_merge, "results/01_deg/Liver_consensus_DEGs.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(heart_merge, "results/01_deg/Heart_consensus_DEGs.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(shared_4,    "results/01_deg/HepatoCardio_shared_DEGs.csv", row.names = FALSE, fileEncoding = "UTF-8")

# ---- Summary Table -----------------------------------------------------------
summary_tbl <- data.frame(
  Cohort = c("GSE14323 (Liver)", "GSE25097 (Liver)", "GSE57338 (Heart HF)", "GSE116250 (Heart HF)",
             "GSE57338 (DCM sens)", "GSE116250 (DCM sens)",
             "Liver Consensus (2/2)", "Heart Consensus (2/2)",
             "Shared 4-Cohort (Concordant Up)", "Shared 4-Cohort (Concordant Down)", "Shared 4-Cohort (Discordant)"),
  Total_Tested_or_Matched = c(
    nrow(deg_14323), nrow(deg_25097), nrow(deg_57338), nrow(deg_116250),
    nrow(deg_57338_dcm), nrow(deg_116250_dcm),
    nrow(liver_merge), nrow(heart_merge),
    sum(shared_4$cross_organ_pattern == "Concordant_Up"),
    sum(shared_4$cross_organ_pattern == "Concordant_Down"),
    sum(shared_4$cross_organ_pattern == "Discordant_Organ")
  ),
  Up_DEGs = c(
    sum(deg_14323$direction == "Up"), sum(deg_25097$direction == "Up"),
    sum(deg_57338$direction == "Up"), sum(deg_116250$direction == "Up"),
    sum(deg_57338_dcm$direction == "Up"), sum(deg_116250_dcm$direction == "Up"),
    sum(liver_merge$liver_dir == "Up"), sum(heart_merge$heart_dir == "Up"),
    sum(shared_4$cross_organ_pattern == "Concordant_Up"), 0, NA
  ),
  Down_DEGs = c(
    sum(deg_14323$direction == "Down"), sum(deg_25097$direction == "Down"),
    sum(deg_57338$direction == "Down"), sum(deg_116250$direction == "Down"),
    sum(deg_57338_dcm$direction == "Down"), sum(deg_116250_dcm$direction == "Down"),
    sum(liver_merge$liver_dir == "Down"), sum(heart_merge$heart_dir == "Down"),
    0, sum(shared_4$cross_organ_pattern == "Concordant_Down"), NA
  ),
  stringsAsFactors = FALSE
)

write.csv(summary_tbl, "results/01_deg/00_bulk_deg_summary.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(summary_tbl)

# ---- 4-Panel Volcano Diagnostic Plot -----------------------------------------
vol_df <- bind_rows(
  deg_14323  %>% mutate(cohort = "GSE14323 (Liver: Cirrhosis vs Normal)"),
  deg_25097  %>% mutate(cohort = "GSE25097 (Liver: Cirrhosis vs Healthy)"),
  deg_57338  %>% mutate(cohort = "GSE57338 (Heart: HF vs Non-Failing)"),
  deg_116250 %>% mutate(cohort = "GSE116250 (Heart: HF vs Non-Failing)")
) %>%
  mutate(negLog10FDR = -log10(pmax(adj.P.Val, 1e-300)))

p_vol <- ggplot(vol_df, aes(x = logFC, y = negLog10FDR, color = direction)) +
  geom_point(alpha = 0.55, size = 0.9) +
  scale_color_manual(values = c("Down" = "#2B5B84", "NS" = "#BDBDBD", "Up" = "#C0392B")) +
  geom_vline(xintercept = c(-LOGFC_CUTOFF, LOGFC_CUTOFF), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(FDR_CUTOFF), linetype = "dashed", color = "grey40") +
  facet_wrap(~ cohort, scales = "free", ncol = 2) +
  theme_bw(base_size = 11) +
  labs(title = "HepatoCardio-CCM: Parallel Liver & Heart Differential Expression",
       x = "log2 Fold Change (Disease vs Control)",
       y = "-log10(FDR)",
       color = "DEG Status") +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"))

ggsave("figures/Fig_Step1_volcano_4cohorts.png", p_vol, width = 10, height = 8, dpi = 300)
message("\n[Done] Step 1b finished! Please send results/01_deg/00_bulk_deg_summary.csv and HepatoCardio_shared_DEGs.csv back.")
