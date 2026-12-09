#!/usr/bin/env Rscript
# ==============================================================================
# HepatoCardio-CCM (肝心轴-CCM) - Step 5:
#   Drug Repositioning & Direct Drug-Gene Interaction Screening
#   1. Enrichr DSigDB Enrichment (Core 5 Panel + 22 Concordant-Up Signature)
#   2. DGIdb v5 GraphQL Direct Drug-Gene Interactions (FDA approval & direction)
#
# Zero new packages needed (uses pre-installed httr2, jsonlite, dplyr, ggplot2)
# Usage (from HepatoCardio-CCM/ working directory):
#   source("07_drug_repositioning.R")
# ==============================================================================

options(stringsAsFactors = FALSE, timeout = 120)

suppressPackageStartupMessages({
  library(httr2)
  library(jsonlite)
  library(dplyr)
  library(ggplot2)
})

# ---- 0. Auto-Configure System Proxy ------------------------------------------
px <- tryCatch(curl::ie_get_proxy_for_url("https://maayanlab.cloud"), error = function(e) "")
if (!is.null(px) && nzchar(px) && !grepl("^DIRECT$", px, ignore.case = TRUE)) {
  px <- trimws(strsplit(sub("^PROXY\\s+", "", px), ";")[[1]][1])
  px <- paste0("http://", sub("^https?://", "", px))
  Sys.setenv(http_proxy = px, https_proxy = px)
  message("[Proxy] Using system proxy: ", px)
}

dir.create("results/05_drug", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

core5_genes <- c("LUM", "ASPN", "MFAP4", "CTSK", "CCL5")
core7_genes <- c("LUM", "ASPN", "MFAP4", "CTSK", "CCL5", "LTBP2", "STEAP3")

# Load 22 Concordant-Up DEGs from Step 1 for higher-power signature enrichment
shared_df <- read.csv("results/01_deg/HepatoCardio_shared_DEGs.csv")
up22_genes <- shared_df$gene[shared_df$cross_organ_pattern == "Concordant_Up"]

# ---- 1. Helper: Enrichr DSigDB Query -----------------------------------------
query_enrichr_dsigdb <- function(genes, label) {
  message(sprintf("\n[Enrichr-DSigDB] Querying %s (%d genes) ...", label, length(genes)))
  add_resp <- httr2::request("https://maayanlab.cloud/Enrichr/addList") |>
    httr2::req_body_multipart(
      list        = paste(genes, collapse = "\n"),
      description = paste0("HepatoCardio-CCM_", label)
    ) |>
    httr2::req_timeout(60) |>
    httr2::req_perform()

  add_json <- jsonlite::fromJSON(httr2::resp_body_string(add_resp))
  uid <- add_json$userListId
  if (is.null(uid)) stop("Enrichr did not return userListId for ", label)

  enr_resp <- httr2::request("https://maayanlab.cloud/Enrichr/enrich") |>
    httr2::req_url_query(userListId = uid, backgroundType = "DSigDB") |>
    httr2::req_timeout(60) |>
    httr2::req_perform()

  enr_json <- jsonlite::fromJSON(httr2::resp_body_string(enr_resp), simplifyVector = FALSE)
  rows_raw <- enr_json[["DSigDB"]]
  if (is.null(rows_raw) || length(rows_raw) == 0) return(data.frame())

  df <- dplyr::bind_rows(lapply(rows_raw, function(r) {
    ov <- unlist(r[[6]])
    data.frame(
      Rank           = as.integer(r[[1]]),
      Drug_Term      = as.character(r[[2]]),
      P_Value        = as.numeric(r[[3]]),
      Odds_Ratio     = round(as.numeric(r[[4]]), 2),
      Combined_Score = round(as.numeric(r[[5]]), 2),
      Adj_P_Value    = as.numeric(r[[7]]),
      Overlap_Count  = length(ov),
      Overlap_Genes  = paste(ov, collapse = ";"),
      stringsAsFactors = FALSE
    )
  }))
  df <- df %>% arrange(Adj_P_Value, desc(Combined_Score))
  message(sprintf("[Enrichr-DSigDB] %s: %d drug signatures returned (%d with Adj.P < 0.05).",
                  label, nrow(df), sum(df$Adj_P_Value < 0.05, na.rm = TRUE)))
  df
}

dsig_core5 <- tryCatch(query_enrichr_dsigdb(core5_genes, "Core5"), error = function(e) {
  message("[WARN] Enrichr Core5 failed: ", e$message); data.frame()
})
dsig_up22 <- tryCatch(query_enrichr_dsigdb(up22_genes, "ConcordantUp22"), error = function(e) {
  message("[WARN] Enrichr Up22 failed: ", e$message); data.frame()
})

if (nrow(dsig_core5) > 0) write.csv(dsig_core5, "results/05_drug/01_DSigDB_Core5_enrichment.csv", row.names = FALSE)
if (nrow(dsig_up22)  > 0) write.csv(dsig_up22,  "results/05_drug/02_DSigDB_ConcordantUp22_enrichment.csv", row.names = FALSE)

# ---- 2. DGIdb v5 GraphQL Direct Drug-Gene Interactions -----------------------
message("\n[DGIdb v5] Querying direct drug-gene interactions for Core 7 targets ...")
gql_query <- sprintf(
  '{ genes(names: [%s]) { nodes { name interactions { drug { name conceptId approved } interactionScore interactionTypes { type directionality } sources { sourceDbName } } } } }',
  paste(sprintf('"%s"', core7_genes), collapse = ", ")
)

dgidb_df <- tryCatch({
  dg_resp <- httr2::request("https://dgidb.org/api/graphql") |>
    httr2::req_body_json(list(query = gql_query)) |>
    httr2::req_timeout(60) |>
    httr2::req_perform()

  dg_json <- jsonlite::fromJSON(httr2::resp_body_string(dg_resp), simplifyVector = FALSE)
  nodes   <- dg_json$data$genes$nodes
  out_rows <- list()
  for (nd in nodes) {
    gname <- nd$name
    for (inter in nd$interactions) {
      itypes <- unique(vapply(inter$interactionTypes, function(x) as.character(x$type %||% ""), character(1)))
      idirs  <- unique(vapply(inter$interactionTypes, function(x) as.character(x$directionality %||% ""), character(1)))
      srcs   <- unique(vapply(inter$sources, function(x) as.character(x$sourceDbName %||% ""), character(1)))
      out_rows[[length(out_rows) + 1]] <- data.frame(
        Gene             = gname,
        Drug             = as.character(inter$drug$name %||% NA),
        Approved         = isTRUE(inter$drug$approved),
        Interaction_Type = paste(itypes[nzchar(itypes)], collapse = ";"),
        Directionality   = paste(idirs[nzchar(idirs)], collapse = ";"),
        Score            = round(as.numeric(inter$interactionScore %||% NA), 3),
        Sources          = paste(srcs[nzchar(srcs)], collapse = ";"),
        stringsAsFactors = FALSE
      )
    }
  }
  res <- dplyr::bind_rows(out_rows) %>%
    arrange(desc(Approved), desc(Score))
  message(sprintf("[DGIdb v5] Retrieved %d direct drug-gene interactions (%d FDA-approved).",
                  nrow(res), sum(res$Approved, na.rm = TRUE)))
  res
}, error = function(e) {
  message("[WARN] DGIdb query failed: ", e$message); data.frame()
})

if (nrow(dgidb_df) > 0) {
  write.csv(dgidb_df, "results/05_drug/03_DGIdb_direct_drug_gene_interactions.csv", row.names = FALSE)
}

# ---- 3. Publication-Ready Drug Repositioning Plot ----------------------------
plot_src <- if (nrow(dsig_core5) >= 10) dsig_core5 else dsig_up22
if (nrow(plot_src) > 0) {
  top_drugs <- head(plot_src, 15) %>%
    mutate(
      Drug_Clean = sub("\\s+(CTD|BOSS|TTD|UP|DOWN).*$", "", Drug_Term),
      Drug_Clean = ifelse(nchar(Drug_Clean) > 38, paste0(substr(Drug_Clean, 1, 35), "..."), Drug_Clean),
      Drug_Clean = make.unique(Drug_Clean),
      Drug_Clean = factor(Drug_Clean, levels = rev(Drug_Clean)),
      negLog10Padj = -log10(pmax(Adj_P_Value, 1e-50))
    )

  p_drug <- ggplot(top_drugs, aes(x = negLog10Padj, y = Drug_Clean, size = Overlap_Count, color = Combined_Score)) +
    geom_segment(aes(x = 0, xend = negLog10Padj, y = Drug_Clean, yend = Drug_Clean),
                 color = "grey75", linewidth = 0.7) +
    geom_point() +
    scale_color_gradient(low = "#2B5B84", high = "#C0392B") +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    theme_bw(base_size = 11) +
    labs(
      title = "HepatoCardio-CCM: Top Candidate Repurposed Drugs (DSigDB)",
      x = "-log10(Adjusted P-value)", y = NULL,
      size = "Matched Core Genes", color = "Combined Score"
    ) +
    theme(axis.text.y = element_text(face = "bold", size = 9.5))

  ggsave("figures/Fig_Step5_Drug_Repositioning.png", p_drug, width = 9.0, height = 6.2, dpi = 300)
}

message("\n================ Top 10 DSigDB Drugs (Core 5) ================")
if (nrow(dsig_core5) > 0) print(head(dsig_core5[, c("Drug_Term", "Overlap_Count", "Overlap_Genes", "Adj_P_Value", "Combined_Score")], 10))
message("\n================ Top 10 DGIdb Direct Interactions ================")
if (nrow(dgidb_df) > 0) print(head(dgidb_df[, c("Gene", "Drug", "Approved", "Interaction_Type", "Score")], 10))
message("\n[Done] Step 5 drug screening finished! Please upload the CSVs in results/05_drug/ to generate the full Fig 1-6 layout & English manuscript draft.")
