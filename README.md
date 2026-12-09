# HepatoCardio-CCM

**Cross-Organ Transcriptomics, Bidirectional Mendelian Randomization, and Single-Cell Ligand–Receptor Profiling Reveal a Conserved Fibroblast–Macrophage Axis Linking Liver Cirrhosis and Heart Failure**

## Overview

This repository contains the custom R analysis scripts and processed summary tables supporting the **HepatoCardio-CCM** study. The five-stage cross-organ analytical workflow integrates four human bulk transcriptomic cohorts, bidirectional disease-level and whole-blood *cis*-eQTL Mendelian randomization (MR), dual-organ single-cell RNA sequencing (scRNA-seq) cellular localization, cross-organ secreted ligand–receptor (L–R) modeling, and dual-database drug repositioning.

## Public Data Sources

All raw and summary-level datasets analyzed in this study are publicly accessible from their original repositories:

* **Bulk Liver Transcriptomics (NCBI GEO):** `GSE14323` (Affymetrix GPL571), `GSE25097` (Rosetta/Merck GPL10687)
* **Bulk Heart Failure Transcriptomics (NCBI GEO):** `GSE57338` (Affymetrix GPL11532), `GSE116250` (GPL16791 RNA-seq)
* **GWAS Summary Statistics:** European-ancestry liver cirrhosis (`GCST90319877`, NHGRI-EBI GWAS Catalog); European-ancestry heart failure (`ebi-a-GCST009541`, IEU OpenGWAS)
* **Whole-Blood *cis*-eQTL Instruments:** `eQTLGen` (`eqtl-a-ENSG*` via IEU OpenGWAS)
* **Single-Cell RNA-seq (NCBI GEO):** Cirrhotic human liver (`GSE136103`), Failing human myocardium (`GSE121893`)

## Repository Structure

```text
HepatoCardio-CCM/
├── README.md
├── LICENSE
├── CITATION.cff
├── scripts/
│   ├── 01_download_bulk_geo.R
│   ├── 02_bulk_deg_and_shared.R
│   ├── 03_bidirectional_mr.R
│   ├── 04_eqtl_mr_and_validation.R
│   ├── 05_plot_step3_roc_and_priority.R
│   ├── 06_scrna_localization_and_comm.R
│   └── 07_drug_repositioning.R
└── results/
    ├── Additional_file_1_Table_S1_Shared_DEGs.xlsx
    ├── Additional_file_2_Table_S2_Bidirectional_MR.xlsx
    ├── Additional_file_3_Table_S3_eQTL_ROC_35.xlsx
    ├── Additional_file_4_Table_S4_scRNA_LR_137.xlsx
    ├── Additional_file_5_Table_S5_Drug_DSigDB.xlsx
    └── Additional_file_6_Table_S6_DGIdb_Direct.xlsx
```

## Execution Order (`scripts/`)

Run the scripts sequentially from the project root directory in **R (v4.5.2)**:

1. `scripts/01_download_bulk_geo.R` — Downloads bulk GEO series matrices, phenotype metadata, and `GSE116250` RPKM tables.
2. `scripts/02_bulk_deg_and_shared.R` — Performs tumor-free sample filtering, non-ischemic DCM sensitivity stratification, `limma-trend` differential expression analysis, and four-cohort shared DEG intersection.
3. `scripts/03_bidirectional_mr.R` — Performs bidirectional two-sample MR (`GCST90319877` <-> `ebi-a-GCST009541`) across five estimators and sensitivity diagnostics (requires `OPENGWAS_JWT` in `~/.Renviron`).
4. `scripts/04_eqtl_mr_and_validation.R` — Performs whole-blood *cis*-eQTL MR, four-cohort diagnostic ROC AUC validation, and multi-criteria candidate prioritization.
5. `scripts/05_plot_step3_roc_and_priority.R` — Generates four-cohort diagnostic ROC curves and prioritized candidate AUC heatmaps.
6. `scripts/06_scrna_localization_and_comm.R` — Maps single-cell lineage localization in cirrhotic liver and failing myocardium and models cross-organ secreted L–R signaling.
7. `scripts/07_drug_repositioning.R` — Screens candidate therapeutic compounds via Enrichr DSigDB and DGIdb v5 GraphQL API.

## Processed Summary Tables (`results/`)

* `Additional_file_1_Table_S1_Shared_DEGs.xlsx`: 35 four-cohort shared liver–heart differentially expressed genes.
* `Additional_file_2_Table_S2_Bidirectional_MR.xlsx`: Bidirectional two-sample MR estimates across five estimators and sensitivity diagnostics.
* `Additional_file_3_Table_S3_eQTL_ROC_35.xlsx`: Four-cohort ROC AUCs, DCM replication, and whole-blood *cis*-eQTL MR summary (21 genes with valid blood IVs; 14 stromal/tissue-restricted genes).
* `Additional_file_4_Table_S4_scRNA_LR_137.xlsx`: 137 active cirrhotic liver-to-failing heart secreted L–R signaling axes (disease-state communication scores).
* `Additional_file_5_Table_S5_Drug_DSigDB.xlsx`: Enrichr DSigDB enrichment outputs for the five-gene core panel and significant hits from the 22-gene concordantly upregulated signature.
* `Additional_file_6_Table_S6_DGIdb_Direct.xlsx`: Deduplicated DGIdb v5 direct drug–gene interactions for the seven prioritized targets.

## License

This project is licensed under the MIT License; see the `LICENSE` file for details.
