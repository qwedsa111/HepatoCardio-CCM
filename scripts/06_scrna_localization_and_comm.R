#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 4:
#   Memory-Safe Single-Cell Localization & Cross-Organ Secreted L-R Communication
#   Zero-Rtools / Pure Sparse Matrix + data.table + ggplot2 (runs in ~1-3 min)
#
# Datasets (place in data/raw/scRNA/ before running):
#   1. Liver Cirrhosis scRNA-seq (GSE136103, Ramachandran et al., Nature 2019):
#        data/raw/scRNA/GSE136103/GSE136103_RAW.tar
#   2. Heart Failure scRNA-seq (GSE121893, Wang et al., Nat Cell Biol 2020):
#        data/raw/scRNA/GSE121893/GSE121893_human_heart_sc_umi.csv.gz
#        data/raw/scRNA/GSE121893/GSE121893_all_heart_cell_cluster_info.txt.gz
#        data/raw/scRNA/GSE121893/GSE121893_human_heart_sc_info.txt.gz
#
# Usage (from HepatoCardio-CCM/ working directory):
#   source("06_scrna_localization_and_comm.R")
# ==============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

dir.create("results/04_scRNA", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Core Targets, Lineage Markers & Curated Secreted L-R Pairs -----------
core_genes <- c("LUM", "ASPN", "MFAP4", "CTSK", "CCL5", "STEAP3", "LTBP2")

liver_markers <- list(
  Macrophage     = c("CD68", "C1QA", "C1QB", "CD163", "LYZ", "TREM2", "MARCO", "CSF1R"),
  Endothelial    = c("PECAM1", "VWF", "CDH5", "KDR", "ENG", "CLEC4G", "STAB2", "PLVAP"),
  Fibroblast_HSC = c("COL1A1", "COL1A2", "COL3A1", "DCN", "ACTA2", "PDGFRB", "RGS5", "LUM"),
  T_NK           = c("CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "KLRD1", "IL7R"),
  B_Plasma       = c("CD79A", "MS4A1", "CD79B", "MZB1", "IGKC", "JCHAIN"),
  Epithelial     = c("ALB", "APOA1", "KRT19", "EPCAM", "SOX9", "KRT7", "TTR")
)

# Curated secreted ligand-receptor pairs (CellChatDB / CellPhoneDB) anchored on
# HepatoCardio-CCM core genes + key fibrotic/inflammatory liver-heart mediators
lr_pairs <- data.frame(
  ligand   = c("CCL5", "CCL5", "CCL5", "CCL5", "CCL5",
               "LUM",  "LUM",  "LUM",  "LUM",
               "ASPN", "ASPN", "ASPN",
               "MFAP4","MFAP4","MFAP4",
               "LTBP2","LTBP2","LTBP2",
               "CTSK", "COL14A1","COL14A1","COL14A1",
               "SPP1", "SPP1", "SPP1",
               "TGFB1","TGFB1"),
  receptor = c("CCR1", "CCR5", "ACKR1","SDC1", "SDC4",
               "ITGB1","TLR4", "EGFR", "CD44",
               "TGFBR1","TGFBR2","ITGB1",
               "ITGAV","ITGB3","ITGB1",
               "TGFBR1","TGFBR2","ITGAV",
               "F2RL1","ITGA1","ITGB1","CD44",
               "CD44", "ITGAV","ITGB1",
               "TGFBR1","TGFBR2"),
  pathway  = c(rep("CCL_Chemokine", 5),
               rep("SLRP_ECM_Fibrosis", 7),
               rep("Microfibril_Integrin", 3),
               rep("Latent_TGFb_Axis", 3),
               "Protease_PAR2",
               rep("Collagen_Integrin", 3),
               rep("SPP1_Macrophage", 3),
               rep("TGFb_Canonical", 2)),
  stringsAsFactors = FALSE
)

keep_gene_set <- unique(c(core_genes, unlist(liver_markers), lr_pairs$ligand, lr_pairs$receptor))

# ==============================================================================
# PART A: HUMAN CIRRHOTIC LIVER scRNA-seq (GSE136103)
# ==============================================================================
message("\n================ [Part A] Liver Cirrhosis scRNA-seq (GSE136103) ================")
tar_file <- "data/raw/scRNA/GSE136103/GSE136103_RAW.tar"
ext_dir  <- "data/raw/scRNA/GSE136103/extracted"
if (!file.exists(tar_file)) {
  stop("Missing GSE136103_RAW.tar at: ", tar_file)
}
if (!dir.exists(ext_dir) || length(list.files(ext_dir, pattern = "matrix\\.mtx\\.gz$")) == 0) {
  dir.create(ext_dir, recursive = TRUE, showWarnings = FALSE)
  message("[Extract] Extracting GSE136103_RAW.tar (~15-30 sec) ...")
  untar(tar_file, exdir = ext_dir)
}

mtx_files <- list.files(ext_dir, pattern = "matrix\\.mtx\\.gz$", full.names = TRUE)
# Keep ONLY human healthy & cirrhotic samples (exclude mouse samples)
is_human_hc <- grepl("(healthy|cirrhotic)", basename(mtx_files), ignore.case = TRUE) &
               !grepl("mouse|mm10|bdl", basename(mtx_files), ignore.case = TRUE)
mtx_files <- sort(mtx_files[is_human_hc])
message(sprintf("[GSE136103] Found %d human healthy/cirrhotic 10x samples.", length(mtx_files)))
if (length(mtx_files) == 0) stop("No human healthy/cirrhotic matrix.mtx.gz files found in ", ext_dir)

liver_expr_list <- list()
liver_meta_list <- list()

for (mf in mtx_files) {
  prefix <- sub("_?matrix\\.mtx\\.gz$", "", mf)
  sname  <- basename(prefix)
  cond   <- ifelse(grepl("cirrhotic", sname, ignore.case = TRUE), "Cirrhosis", "Healthy")

  gf <- paste0(prefix, "_genes.tsv.gz")
  if (!file.exists(gf)) gf <- paste0(prefix, "_features.tsv.gz")
  bf <- paste0(prefix, "_barcodes.tsv.gz")
  if (!file.exists(gf) || !file.exists(bf)) next

  mat <- Matrix::readMM(mf)
  mat <- as(mat, "CsparseMatrix")
  genes_df <- data.table::fread(gf, header = FALSE, data.table = FALSE)
  syms <- if (ncol(genes_df) >= 2) as.character(genes_df[[2]]) else as.character(genes_df[[1]])
  bcs  <- data.table::fread(bf, header = FALSE, data.table = FALSE)[[1]]

  # QC filtering
  n_umi  <- Matrix::colSums(mat)
  n_feat <- Matrix::colSums(mat > 0)
  mt_idx <- grep("^MT-", syms, ignore.case = TRUE)
  pct_mt <- if (length(mt_idx) > 0) 100 * Matrix::colSums(mat[mt_idx, , drop = FALSE]) / pmax(n_umi, 1) else rep(0, ncol(mat))

  keep_c <- (n_feat >= 200) & (n_umi >= 500) & (pct_mt <= 20)
  if (sum(keep_c) < 30) next
  mat   <- mat[, keep_c, drop = FALSE]
  n_umi <- n_umi[keep_c]
  bcs   <- paste0(sname, "_", bcs[keep_c])

  # Subset to our target + marker + L-R gene set BEFORE dense conversion (keeps RAM < 500 MB!)
  keep_g <- syms %in% keep_gene_set
  sub_m  <- mat[keep_g, , drop = FALSE]
  sub_s  <- syms[keep_g]

  # Normalize log1p(1e4 * count / total_umi)
  scale_vec <- 1e4 / pmax(n_umi, 1)
  sub_m <- sub_m %*% Matrix::Diagonal(x = scale_vec)
  sub_m@x <- log1p(sub_m@x)

  # Collapse any duplicate symbols by sum/max
  dense_m <- as.matrix(sub_m)
  if (any(duplicated(sub_s))) {
    dense_m <- rowsum(dense_m, group = sub_s)
  } else {
    rownames(dense_m) <- sub_s
  }
  colnames(dense_m) <- bcs

  # Assign cell lineage by highest mean canonical marker score
  score_mat <- sapply(liver_markers, function(mk) {
    mk_in <- intersect(mk, rownames(dense_m))
    if (length(mk_in) == 0) return(rep(0, ncol(dense_m)))
    colMeans(dense_m[mk_in, , drop = FALSE])
  })
  best_idx   <- max.col(score_mat, ties.method = "first")
  best_score <- score_mat[cbind(seq_len(nrow(score_mat)), best_idx)]
  cell_type  <- ifelse(best_score >= 0.25, colnames(score_mat)[best_idx], "Other")

  # Pad missing genes from keep_gene_set with 0 so all samples have identical rows
  full_m <- matrix(0, nrow = length(keep_gene_set), ncol = ncol(dense_m),
                   dimnames = list(keep_gene_set, colnames(dense_m)))
  full_m[rownames(dense_m), ] <- dense_m

  liver_expr_list[[sname]] <- full_m
  liver_meta_list[[sname]] <- data.frame(
    cell_id   = bcs,
    sample    = sname,
    condition = cond,
    cell_type = cell_type,
    stringsAsFactors = FALSE
  )
  message(sprintf("  [Liver] %-28s | %s | QC cells = %d", sname, cond, ncol(full_m)))
}

liver_expr <- do.call(cbind, liver_expr_list)
liver_meta <- dplyr::bind_rows(liver_meta_list)
rm(liver_expr_list, liver_meta_list); gc()

message("\n[Liver] Cell counts by condition x lineage:")
print(table(liver_meta$cell_type, liver_meta$condition))

# Summarize liver core gene expression per lineage x condition
summarize_sc_expr <- function(expr_mat, meta_df, organ_label, dis_label, ctrl_label) {
  rows <- list()
  cts  <- setdiff(unique(meta_df$cell_type), "Other")
  for (ct in cts) {
    idx_all  <- which(meta_df$cell_type == ct)
    idx_dis  <- which(meta_df$cell_type == ct & meta_df$condition == dis_label)
    idx_ctrl <- which(meta_df$cell_type == ct & meta_df$condition == ctrl_label)
    for (g in core_genes) {
      if (!(g %in% rownames(expr_mat))) next
      v_dis  <- expr_mat[g, idx_dis]
      v_ctrl <- expr_mat[g, idx_ctrl]
      pval <- if (length(v_dis) >= 10 && length(v_ctrl) >= 10) {
        tryCatch(wilcox.test(v_dis, v_ctrl)$p.value, error = function(e) NA_real_)
      } else NA_real_
      rows[[length(rows) + 1]] <- data.frame(
        Organ         = organ_label,
        Cell_Type     = ct,
        Gene          = g,
        N_Disease     = length(v_dis),
        N_Control     = length(v_ctrl),
        Mean_Disease  = round(mean(v_dis), 4),
        Mean_Control  = round(mean(v_ctrl), 4),
        Pct_Disease   = round(100 * mean(v_dis > 0), 2),
        Pct_Control   = round(100 * mean(v_ctrl > 0), 2),
        Diff_Mean     = round(mean(v_dis) - mean(v_ctrl), 4),
        Wilcox_P      = pval,
        stringsAsFactors = FALSE
      )
    }
  }
  out <- dplyr::bind_rows(rows)
  out$FDR <- p.adjust(out$Wilcox_P, method = "BH")
  out
}

liver_summary <- summarize_sc_expr(liver_expr, liver_meta, "Liver_GSE136103", "Cirrhosis", "Healthy")
write.csv(liver_summary, "results/04_scRNA/01_liver_scRNA_core_expression.csv", row.names = FALSE)

# ==============================================================================
# PART B: HUMAN HEART FAILURE scRNA-seq (GSE121893)
# ==============================================================================
message("\n================ [Part B] Heart Failure scRNA-seq (GSE121893) ================")
heart_umi_file  <- "data/raw/scRNA/GSE121893/GSE121893_human_heart_sc_umi.csv.gz"
heart_info_file <- "data/raw/scRNA/GSE121893/GSE121893_all_heart_cell_cluster_info.txt.gz"
if (!file.exists(heart_umi_file) || !file.exists(heart_info_file)) {
  stop("Missing GSE121893 files in data/raw/scRNA/GSE121893/!")
}

h_umi_dt <- data.table::fread(heart_umi_file, data.table = FALSE)
gene_col_h <- colnames(h_umi_dt)[1]
h_genes <- as.character(h_umi_dt[[gene_col_h]])
h_mat   <- as.matrix(h_umi_dt[, -1, drop = FALSE])
storage.mode(h_mat) <- "numeric"
rownames(h_mat) <- h_genes
rm(h_umi_dt); gc()

# Log-normalize heart UMI matrix: log1p(1e4 * count / total_umi)
h_totals <- colSums(h_mat, na.rm = TRUE)
h_keep_g <- intersect(keep_gene_set, rownames(h_mat))
h_sub    <- h_mat[h_keep_g, , drop = FALSE]
h_sub    <- log1p(sweep(h_sub, 2, 1e4 / pmax(h_totals, 1), "*"))

heart_expr <- matrix(0, nrow = length(keep_gene_set), ncol = ncol(h_sub),
                     dimnames = list(keep_gene_set, colnames(h_sub)))
heart_expr[rownames(h_sub), ] <- h_sub
rm(h_mat, h_sub); gc()

# Load author-published cell cluster & condition metadata
h_meta_raw <- data.table::fread(heart_info_file, data.table = FALSE)
message("[GSE121893] Metadata columns: ", paste(colnames(h_meta_raw), collapse = ", "))

# Auto-detect cell ID column
id_col_h <- colnames(h_meta_raw)[which.max(sapply(h_meta_raw, function(x) sum(as.character(x) %in% colnames(heart_expr))))]
common_h <- intersect(colnames(heart_expr), as.character(h_meta_raw[[id_col_h]]))
message(sprintf("[GSE121893] Matched %d heart cells between UMI matrix and cluster info.", length(common_h)))

h_meta <- h_meta_raw[match(common_h, as.character(h_meta_raw[[id_col_h]])), , drop = FALSE]
heart_expr <- heart_expr[, common_h, drop = FALSE]

# Auto-detect cell type and condition columns
ct_col_h <- grep("celltype|cell_type|cluster|type", colnames(h_meta), ignore.case = TRUE, value = TRUE)[1]
raw_ct   <- as.character(h_meta[[ct_col_h]])
# Harmonize standard Wang et al. GSE121893 abbreviations (CM, FB, EC, MP, SMC)
heart_ct <- dplyr::case_when(
  grepl("^MP|macro|myeloid|mono", raw_ct, ignore.case = TRUE) ~ "Macrophage",
  grepl("^EC|endo",               raw_ct, ignore.case = TRUE) ~ "Endothelial",
  grepl("^FB|fibro",              raw_ct, ignore.case = TRUE) ~ "Fibroblast",
  grepl("^CM|cardio|myocyte",     raw_ct, ignore.case = TRUE) ~ "Cardiomyocyte",
  grepl("^SMC|smooth",            raw_ct, ignore.case = TRUE) ~ "SmoothMuscle",
  TRUE ~ raw_ct
)

cond_col_h <- grep("condition|disease|group|state|orig|sample|donor|patient", colnames(h_meta), ignore.case = TRUE, value = TRUE)
cond_str   <- if (length(cond_col_h) > 0) apply(h_meta[, cond_col_h, drop = FALSE], 1, paste, collapse = "_") else common_h
# In GSE121893, normal samples are typically labeled N1..N14 or Normal; HF are dHF/cHF/DCM/ICM/HF
heart_cond <- ifelse(grepl("dHF|cHF|DCM|ICM|HF|fail|disease", cond_str, ignore.case = TRUE), "HeartFailure", "Normal")

heart_meta <- data.frame(
  cell_id   = common_h,
  condition = heart_cond,
  cell_type = heart_ct,
  stringsAsFactors = FALSE
)
message("\n[Heart] Cell counts by condition x lineage:")
print(table(heart_meta$cell_type, heart_meta$condition))

heart_summary <- summarize_sc_expr(heart_expr, heart_meta, "Heart_GSE121893", "HeartFailure", "Normal")
write.csv(heart_summary, "results/04_scRNA/02_heart_scRNA_core_expression.csv", row.names = FALSE)

# ==============================================================================
# PART C: CROSS-ORGAN SECRETED LIGAND-RECEPTOR COMMUNICATION (LIVER -> HEART)
# ==============================================================================
message("\n================ [Part C] Liver -> Heart Secreted L-R Communication ================")
focus_liver_ct <- intersect(c("Fibroblast_HSC", "Macrophage", "Endothelial"), unique(liver_meta$cell_type))
focus_heart_ct <- intersect(c("Fibroblast", "Macrophage", "Endothelial", "Cardiomyocyte"), unique(heart_meta$cell_type))

comm_rows <- list()
for (i in seq_len(nrow(lr_pairs))) {
  lig <- lr_pairs$ligand[i]
  rec <- lr_pairs$receptor[i]
  pw  <- lr_pairs$pathway[i]
  if (!(lig %in% rownames(liver_expr)) || !(rec %in% rownames(heart_expr))) next

  for (lct in focus_liver_ct) {
    l_dis_idx  <- which(liver_meta$cell_type == lct & liver_meta$condition == "Cirrhosis")
    l_ctrl_idx <- which(liver_meta$cell_type == lct & liver_meta$condition == "Healthy")
    if (length(l_dis_idx) < 10) next

    lig_dis  <- mean(liver_expr[lig, l_dis_idx])
    lig_ctrl <- if (length(l_ctrl_idx) >= 10) mean(liver_expr[lig, l_ctrl_idx]) else 0
    lig_pct  <- 100 * mean(liver_expr[lig, l_dis_idx] > 0)
    if (lig_pct < 5) next  # Require >= 5% expressing sender cells

    for (hct in focus_heart_ct) {
      h_dis_idx  <- which(heart_meta$cell_type == hct & heart_meta$condition == "HeartFailure")
      h_ctrl_idx <- which(heart_meta$cell_type == hct & heart_meta$condition == "Normal")
      if (length(h_dis_idx) < 10) next

      rec_dis  <- mean(heart_expr[rec, h_dis_idx])
      rec_ctrl <- if (length(h_ctrl_idx) >= 10) mean(heart_expr[rec, h_ctrl_idx]) else 0
      rec_pct  <- 100 * mean(heart_expr[rec, h_dis_idx] > 0)
      if (rec_pct < 5) next  # Require >= 5% expressing receiver cells

      score_dis  <- sqrt(lig_dis * rec_dis)
      score_ctrl <- sqrt(lig_ctrl * rec_ctrl)
      log2_fc_comm <- log2((score_dis + 0.01) / (score_ctrl + 0.01))

      comm_rows[[length(comm_rows) + 1]] <- data.frame(
        Liver_Sender    = lct,
        Heart_Receiver  = hct,
        Ligand          = lig,
        Receptor        = rec,
        LR_Pair         = paste0(lig, " -> ", rec),
        Pathway         = pw,
        Liver_Lig_Mean  = round(lig_dis, 4),
        Liver_Lig_Pct   = round(lig_pct, 1),
        Heart_Rec_Mean  = round(rec_dis, 4),
        Heart_Rec_Pct   = round(rec_pct, 1),
        Comm_Score_Dis  = round(score_dis, 4),
        Comm_Score_Ctrl = round(score_ctrl, 4),
        Comm_Log2FC     = round(log2_fc_comm, 3),
        stringsAsFactors = FALSE
      )
    }
  }
}

comm_df <- dplyr::bind_rows(comm_rows) %>%
  arrange(desc(Comm_Score_Dis))
write.csv(comm_df, "results/04_scRNA/03_liver_to_heart_secreted_LR_comm.csv", row.names = FALSE)
message(sprintf("[Comm] Identified %d active Liver->Heart secreted L-R axes.", nrow(comm_df)))

# ==============================================================================
# PART D: PUBLICATION-READY DOTPLOT & CROSS-ORGAN L-R BUBBLE PLOT
# ==============================================================================
both_sc <- dplyr::bind_rows(liver_summary, heart_summary) %>%
  mutate(Gene = factor(Gene, levels = rev(core_genes)))

p_dot <- ggplot(both_sc, aes(x = Cell_Type, y = Gene, size = Pct_Disease, color = Mean_Disease)) +
  geom_point() +
  scale_color_gradient(low = "#EBF5FB", high = "#C0392B") +
  scale_size_continuous(range = c(1.5, 9), limits = c(0, 100)) +
  facet_wrap(~ Organ, scales = "free_x", ncol = 2) +
  theme_bw(base_size = 11) +
  labs(
    title = "HepatoCardio-CCM: Single-Cell Localization of Core Targets",
    x = NULL, y = NULL, size = "% Expressing (Disease)", color = "Mean LogNorm"
  ) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    strip.text  = element_text(face = "bold")
  )
ggsave("figures/Fig_Step4A_scRNA_DotPlot_Liver_Heart.png", p_dot, width = 10.5, height = 5.5, dpi = 300)

if (nrow(comm_df) > 0) {
  top_comm <- head(comm_df, 30) %>%
    mutate(Axis = paste0(Liver_Sender, " -> ", Heart_Receiver))
  p_comm <- ggplot(top_comm, aes(x = Axis, y = LR_Pair, size = Comm_Score_Dis, color = Comm_Log2FC)) +
    geom_point() +
    scale_color_gradient2(low = "#2B5B84", mid = "#F7F7F7", high = "#C0392B", midpoint = 0) +
    theme_bw(base_size = 10) +
    labs(
      title = "Cross-Organ Secreted Signaling: Cirrhotic Liver -> Failing Heart (Top 30)",
      x = "Liver Sender -> Heart Receiver", y = "Ligand -> Receptor",
      size = "Comm Score", color = "Log2FC (Dis/Ctrl)"
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, size = 8.5),
      axis.text.y = element_text(face = "bold", size = 9)
    )
  ggsave("figures/Fig_Step4B_LiverToHeart_LR_Bubble.png", p_comm, width = 10.5, height = 7.5, dpi = 300)
}

message("\n[Done] Step 4 finished! Please upload the 3 CSVs in results/04_scRNA/ back to continue.")
