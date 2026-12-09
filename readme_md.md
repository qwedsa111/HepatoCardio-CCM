# HepatoCardio-CCM

**Cross-Organ Transcriptomics, Bidirectional Mendelian Randomization, and Single-Cell Ligand–Receptor Profiling Reveal a Conserved Fibroblast–Macrophage Axis Linking Liver Cirrhosis and Heart Failure**

## Overview

This repository contains the custom R analysis scripts and processed summary tables supporting the **HepatoCardio-CCM** study. The pipeline integrates four human bulk transcriptomic cohorts, bidirectional disease-level and whole-blood *cis*-eQTL Mendelian randomization (MR), dual-organ single-cell RNA sequencing (scRNA-seq) cellular localization, cross-organ secreted ligand–receptor (L–R) modeling, and dual-database drug repositioning.

## Public Data Sources

All primary datasets analyzed in this study are publicly available from their original repositories:

* **Bulk Liver Transcriptomics (NCBI GEO):** `GSE14323` (Affymetrix GPL571), `GSE25097` (Rosetta/Merck GPL10687)
* **Bulk Heart Failure Transcriptomics (NCBI GEO):** `GSE57338` (Affymetrix GPL11532), `GSE116250` (GPL16791 RNA-seq)
* **GWAS Summary Statistics:** Liver cirrhosis (`GCST90319877`, NHGRI-EBI GWAS Catalog); Heart failure (`ebi-a-GCST009541`, IEU OpenGWAS)
* **Whole-Blood *cis*-eQTL Instruments:** `eQTLGen` (`eqtl-a-ENSG*` via IEU OpenGWAS)
* **Single-Cell RNA-seq (NCBI GEO):** Cirrhotic human liver (`GSE136103`), Failing human myocardium (`GSE121893`)

## Analysis Pipeline (`scripts/`)

Run the scripts sequentially from the project root directory (`HepatoCardio-CCM/`) in **R (v4.5.2)**:

1. `scripts/01_download_bulk_geo.R` — Downloads bulk GEO series matrices, phenotype metadata, and `GSE116250` RPKM tables.
2. `scripts/02_bulk_deg_and_shared.R` — Performs tumor-free sample filtering, non-ischemic DCM sensitivity stratification, `limma-trend` differential expression analysis, and four-cohort shared DEG intersection.
3. `scripts/03_bidirectional_mr.R` — Executes bidirectional two-sample MR (`GCST90319877` ↔ `ebi-a-GCST009541`) across five estimators and sensitivity diagnostics (requires `OPENGWAS_JWT` in `~/.Renviron`).
4. `scripts/04_eqtl_mr_and_validation.R` — Performs whole-blood *cis*-eQTL MR, four-cohort diagnostic ROC AUC evaluation, and multi-criteria candidate prioritization.
5. `scripts/05_plot_step3_roc_and_priority.R` — Generates multi-cohort diagnostic ROC curves and candidate AUC heatmaps.
6. `scripts/06_scrna_localization_and_comm.R` — Evaluates single-cell lineage localization across cirrhotic liver and failing myocardium and models cross-organ secreted L–R communication.
7. `scripts/07_drug_repositioning.R` — Screens candidate therapeutic agents via Enrichr DSigDB and DGIdb v5 GraphQL API.

## Processed Results (`results/`)

* `Additional_file_1_Table_S1_Shared_DEGs.xlsx`: 35 four-cohort shared liver–heart DEGs.
* `Additional_file_2_Table_S2_Bidirectional_MR.xlsx`: Bidirectional two-sample MR estimates and sensitivity diagnostics.
* `Additional_file_3_Table_S3_eQTL_ROC_35.xlsx`: Four-cohort ROC AUCs, DCM replication, and whole-blood *cis*-eQTL MR results.
* `Additional_file_4_Table_S4_scRNA_LR_137.xlsx`: 137 active liver-to-heart secreted L–R communication axes.
* `Additional_file_5_Table_S5_Drug_DSigDB.xlsx`: Enrichr DSigDB candidate compound enrichment results.
* `Additional_file_6_Table_S6_DGIdb_Direct.xlsx`: Deduplicated DGIdb v5 direct drug–gene interactions.

## License

This project is licensed under the MIT License - see the `LICENSE` file for details.