#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 1: Download Bulk GEO Datasets
# Datasets:
#   Liver : GSE14323 (Microarray), GSE25097 (Microarray)
#   Heart : GSE57338 (Microarray), GSE116250 (RNA-seq; RPKM in supp files)
#
# Usage:
#   1. Create local project folder: HepatoCardio-CCM/
#   2. Put this script in:          HepatoCardio-CCM/scripts/01_download_bulk_geo.R
#   3. Set working directory to HepatoCardio-CCM/ and run:
#        source("scripts/01_download_bulk_geo.R")
#      or from terminal:
#        Rscript scripts/01_download_bulk_geo.R
#
# Outputs:
#   - data/raw/bulk/<GSE>/             Raw GEO series matrix / supp files & .rds
#   - results/01_pheno_preview/*_pheno_preview.csv  (Send these CSVs back!)
# ==============================================================================

options(stringsAsFactors = FALSE)
options(timeout = 600)          # 10 min timeout for large GEO downloads
Sys.setenv(VROOM_CONNECTION_SIZE = 500072) # Prevent buffer error on large series matrices

# ---- 1. Install / Load Required Packages -------------------------------------
ensure_pkg <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("[Install] Installing %s ...", pkg))
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      }
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

ensure_pkg("Biobase", bioc = TRUE)
ensure_pkg("GEOquery", bioc = TRUE)

# ---- 2. Initialize Project Directory Structure -------------------------------
dirs <- c(
  "scripts",
  "data/raw/bulk",
  "data/raw/gwas",
  "data/raw/scRNA",
  "data/processed",
  "results/01_pheno_preview",
  "results/01_deg",
  "results/02_mr",
  "results/03_candidates",
  "results/04_scRNA",
  "results/05_drug",
  "figures"
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
message("[Init] Project directories verified under: ", normalizePath(getwd()))

# ---- 3. Helper: Extract Clean Phenotype Preview Table ------------------------
extract_pheno_preview <- function(eset, gse_id, platform_id) {
  pd <- Biobase::pData(eset)
  if (nrow(pd) == 0) return(NULL)

  keep_cols <- c(
    "geo_accession", "title", "source_name_ch1", "organism_ch1", "platform_id"
  )
  char_cols <- grep("characteristics_ch1|description|disease|tissue|group|etiology|stage",
                    colnames(pd), ignore.case = TRUE, value = TRUE)
  selected <- unique(c(intersect(keep_cols, colnames(pd)), char_cols))

  out <- pd[, selected, drop = FALSE]
  out$dataset <- gse_id
  out$platform <- platform_id
  out$n_features_in_matrix <- nrow(Biobase::exprs(eset))
  out <- out[, c("dataset", "platform", "n_features_in_matrix", selected), drop = FALSE]
  rownames(out) <- NULL
  return(out)
}

# ---- 4. Download GEO Series Matrices & Metadata ------------------------------
bulk_plan <- list(
  list(gse = "GSE14323",  organ = "liver", type = "microarray", supp = FALSE),
  list(gse = "GSE25097",  organ = "liver", type = "microarray", supp = FALSE),
  list(gse = "GSE57338",  organ = "heart", type = "microarray", supp = FALSE),
  list(gse = "GSE116250", organ = "heart", type = "rnaseq",     supp = TRUE)
)

summary_rows <- list()

for (item in bulk_plan) {
  gse_id <- item$gse
  gse_dir <- file.path("data/raw/bulk", gse_id)
  dir.create(gse_dir, recursive = TRUE, showWarnings = FALSE)

  message(sprintf("\n================ [%s | %s | %s] ================",
                  gse_id, item$organ, item$type))

  # Fetch Series Matrix (GSEMatrix = TRUE). getGPL = FALSE keeps download fast;
  # GPL annotation will be fetched cleanly in Step 1b if needed.
  gset_list <- tryCatch(
    GEOquery::getGEO(
      GEO       = gse_id,
      destdir   = gse_dir,
      GSEMatrix = TRUE,
      getGPL    = FALSE
    ),
    error = function(e) {
      message(sprintf("[ERROR] Failed to download %s: %s", gse_id, e$message))
      return(NULL)
    }
  )

  if (is.null(gset_list) || length(gset_list) == 0) next

  # Save full ExpressionSet list as RDS for Step 1b
  rds_path <- file.path(gse_dir, sprintf("%s_gset_list.rds", gse_id))
  saveRDS(gset_list, file = rds_path)
  message(sprintf("[Saved] %s (%d platform object(s))", rds_path, length(gset_list)))

  # Export phenotype preview per platform (handles multi-platform series like GSE14323)
  for (i in seq_along(gset_list)) {
    eset <- gset_list[[i]]
    plat <- unique(as.character(Biobase::pData(eset)$platform_id))
    plat_tag <- if (length(plat) == 1 && nzchar(plat)) plat else paste0("plat", i)

    pheno_df <- extract_pheno_preview(eset, gse_id, plat_tag)
    if (!is.null(pheno_df)) {
      suffix <- if (length(gset_list) > 1) paste0("_", plat_tag) else ""
      csv_path <- file.path(
        "results/01_pheno_preview",
        sprintf("%s%s_pheno_preview.csv", gse_id, suffix)
      )
      write.csv(pheno_df, file = csv_path, row.names = FALSE, fileEncoding = "UTF-8")
      message(sprintf("[Exported] %s (samples = %d, features = %d)",
                      csv_path, nrow(pheno_df), nrow(Biobase::exprs(eset))))

      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        dataset  = gse_id,
        organ    = item$organ,
        type     = item$type,
        platform = plat_tag,
        n_samples  = nrow(pheno_df),
        n_features = nrow(Biobase::exprs(eset)),
        pheno_csv  = csv_path,
        stringsAsFactors = FALSE
      )
    }
  }

  # Download supplementary expression file for RNA-seq dataset (GSE116250_rpkm.txt.gz)
  if (isTRUE(item$supp)) {
    message(sprintf("[Supp] Fetching supplementary files for %s ...", gse_id))
    supp_res <- tryCatch(
      GEOquery::getGEOSuppFiles(
        GEO         = gse_id,
        makeDirectory = FALSE,
        baseDir     = gse_dir,
        fetch_files = TRUE
      ),
      error = function(e) {
        message(sprintf("[WARN] Supplementary download failed for %s: %s", gse_id, e$message))
        return(NULL)
      }
    )
    if (!is.null(supp_res)) {
      message("[Supp] Downloaded: ", paste(rownames(supp_res), collapse = ", "))
    }
  }
}

# ---- 5. Save Run Summary & Session Info --------------------------------------
if (length(summary_rows) > 0) {
  summary_df <- do.call(rbind, summary_rows)
  summary_path <- "results/01_pheno_preview/00_bulk_download_summary.csv"
  write.csv(summary_df, file = summary_path, row.names = FALSE, fileEncoding = "UTF-8")
  message("\n================ Download Summary ================")
  print(summary_df)
}

writeLines(capture.output(sessionInfo()), "results/01_pheno_preview/sessionInfo_step1.txt")
message("\n[Done] Step 1 finished! Please send the *_pheno_preview.csv files in results/01_pheno_preview/ back to continue.")
