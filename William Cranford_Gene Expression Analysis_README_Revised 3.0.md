# ERBB2 Gene Expression Analysis in Breast Cancer

**Author:** William Cranford  
**Module:** ANAT40040 – Biological Principles and Cellular Organisation  
**Assignment:** 2 – Gene Expression Analysis and Interpretation  
**Version:** Revised 3.0

This project investigates differences in gene expression between breast tumours
with and without ERBB2 copy-number gains. Following the assignment definition,
tumours with an ERBB2 CNA greater than zero are classified as amplified.
The primary dataset is TCGA Breast Invasive Carcinoma (PanCancer Atlas);
METABRIC is used to independently validate findings relating to drug absorption,
distribution, metabolism and excretion (ADME).

## Repository organisation

The repository contains the R script and this README:

```text
William Cranford_Gene Expression Analysis_R Script_Revised 3.0.R   # Main analysis (sections 0–6)
William Cranford_Gene Expression Analysis_README_Revised 3.0.md  # Instructions for reproducing the analysis
```

Other files are required in the project directory or are generated when the script runs. They
do not need to be uploaded to GitHub.

| File or folder | Purpose |
| --- | --- |
| `brca_tcga_pan_can_atlas_2018_clinical_data.tsv` | Clinical data export (required input; obtain separately) |
| `TCGA_expression_matrix.rds`, `TCGA_metadata.rds` | Prepared expression and metadata (optional inputs; generated if absent) |
| `TCGA_RNA_batches/`, `TCGA_ERBB2_CNA.rds` | Cache and CNA data generated during acquisition |
| `TCGA_DE_*.csv`, `TCGA_top10_*.csv`, `TCGA_metadata.csv` | Differential expression and metadata tables |
| `TCGA_DESeq2_object.rds`, `TCGA_VST.rds` | Fitted DESeq2 object and variance-stabilised expression |
| `TCGA_*.png`, `TCGA_*_summary.txt` | Figures and analysis summaries |
| `TCGA_enrichment/` | GO, KEGG and Reactome results |
| `TCGA_survival/` | LASSO Cox model and survival results |
| `METABRIC_validation/` | Independent validation results |
| `session_info.txt` | Versions of R and installed packages |

## Data sources

- [TCGA Breast Invasive Carcinoma, PanCancer Atlas](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018)
- [METABRIC Breast Cancer](https://www.cbioportal.org/study/summary?id=brca_metabric)
- [cBioPortal API](https://www.cbioportal.org/api)

The TCGA profiles are `brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna` (RSEM)
and `brca_tcga_pan_can_atlas_2018_gistic` (discrete CNA). The METABRIC
profiles are `brca_metabric_mrna` (log2 microarray intensities) and
`brca_metabric_cna` (discrete CNA).

The TCGA expression and CNA values are acquired from the corresponding cBioPortal
molecular profiles via the API, rather than by extracting the
`data_mrna_seq_v2_rsem.txt` and `data_cna.txt` files from the study archive.
Clinical data are obtained from the study's clinical export rather than the
archive's `data_clinical_patient.txt`. Sample identifiers are used to align
the molecular datasets and the clinical export, and patient identifiers
are checked for the survival analysis.

## Reproducing the analysis

1. Clone or download the repository and open its directory as an RStudio or
   Posit Cloud project. Use the R/Bioconductor versions compatible with the
   installed packages. R 4.6.x was used during the analyses. The script uses
   the native pipe (`|>`) and `list_rbind()`, so it needs R 4.1 or later,
   purrr 1.0 or later and dplyr 1.1 or later.
2. From the TCGA study's Clinical Data tab, export the complete patient/sample
   clinical table (all samples, without filters) as a TSV. Place it in the
   project directory with the filename
   `brca_tcga_pan_can_atlas_2018_clinical_data.tsv`. The required columns are
   **Patient ID**, **Sample ID**, **Overall Survival (Months)** and
   **Overall Survival Status**.
3. If you already have the prepared `TCGA_expression_matrix.rds` and
   `TCGA_metadata.rds`, place them alongside the script. Otherwise, the
   script retrieves the CNA and RNA expression via the cBioPortal API.
   The RNA downloads are cached in batches to allow a resumed run.
4. Restart R, then run the script from the project directory. Starting from a
   fresh session matters because dplyr must be loaded after the Bioconductor
   packages, which have their own `select()` and `filter()` functions:

   ```r
   source("William Cranford_Gene Expression Analysis_R Script_Revised 3.0.R")
   ```

   The script installs missing CRAN and Bioconductor packages. Internet
   access is needed for installations and API/database queries. Full RNA
   acquisition and DESeq2 can take time and several GB of working memory;
   section-by-section execution in RStudio is also supported.
   Existing result files with the same names will be overwritten, so keep a
   separate copy of any previous results you wish to retain.

5. Review the CSV files, PNGs and text summaries. The script produces
   `session_info.txt` to record the versions used by the run.

## Analysis sections

| Section | Purpose |
| --- | --- |
| 0 | Install and load packages, and read the clinical data. |
| 1 | Match CNA and RNA samples using sample identifiers and check expression quality. Classify CNA > 0 as amplified, including +1 gain and +2 amplification, and known CNA ≤ 0 as non-amplified. Clinical data are matched by sample ID in section 5. |
| 2 | Round RSEM values as in the module practical; retain genes with expression ≥10 in at least 3 samples. Apply DESeq2 (design ~ Group) and rank significant genes by absolute log2 fold change. |
| 3 | Annotate genes, perform VST, generate a volcano plot highlighting the ten genes with largest absolute significant log2 fold changes (and ERBB2 as a reference), PCA (500 variable genes) and heatmap (20 lowest adjusted p-values). |
| 4 | Perform separate GO BP, KEGG and Reactome over-representation analyses on up/downregulated genes (FDR < 0.05, absolute log2FC ≥ 1), using tested genes as background. Repeat GO using FDR alone. |
| 5 | Use VST expression of the statistically significant genes with at least a two-fold change (589 in the original analysis) in a LASSO Cox model; split 80:20 by event, tune lambda with five-fold training CV and assess C-index and held-out Kaplan–Meier curves. |
| 6 | Validate ABCC2 and UGT3A2 in METABRIC using Welch tests and Holm correction. Assess six further ADME genes with BH correction across all eight; ERBB2 is a separate positive control. |

## Main outputs and reference results

| Analysis | Original result | Output |
| --- | --- | --- |
| TCGA cohort | 1,068 matched tumours; 328 CNA-positive, 740 non-positive | TCGA_metadata.csv |
| Differential expression | 18,442 tested; 9,706 FDR-significant; 589 at additionally ≥2-fold | TCGA_DE_results.csv, TCGA_top10_annotated.csv |
| Visualisation | PC1 20.5%, PC2 7.6% | TCGA_volcano_revised.png, TCGA_PCA.png, TCGA_heatmap.png |
| Reactome | Drug ADME adjusted p = 4.90e-4 | TCGA_enrichment/Reactome_upregulated.csv |
| Survival | 1,055 eligible; 11 nonzero coefficients at lambda.min; test C-index 0.617 | TCGA_survival/Survival_analysis_summary.txt |
| METABRIC | 1,980 matched patients; ABCC2 and UGT3A2 reproduced (Holm p = 8.32e-6 and 0.0124) | METABRIC_validation/METABRIC_validation_results.csv |

## Figure notes

The volcano plot highlights the ten statistically significant genes ranked by
absolute log2 fold change in gold, with ERBB2 labelled separately. The PCA
uses the 500 most variable genes; the heatmap uses the 20 genes with the
lowest adjusted p-values. These gene selections serve different purposes.
The revised volcano plot uses the same differential expression results as the
original plot, with only the visual highlighting and labels changed.

## Interpretation and limitations

- The comparison is defined by the assignment (CNA > 0 vs. CNA ≤ 0), not clinical
  HER2-positive status. Low-level gains and high-level amplifications are
  combined.
- Integer-rounded RSEM estimates are not raw counts, so DESeq2 p-values
  should be interpreted cautiously.
- DE and VST were obtained before splitting TCGA for survival; the held-out
  performance is conditional on full-cohort expression preprocessing and
  is not a wholly independent survival-model validation.
- The independent cohort uses microarray rather than RNA-seq expression.
  The validation tests direction and significance, not equivalent fold changes.
- The study is observational and does not measure treatment-specific response.
  Association with ADME expression is not proof of drug resistance.
- The script combines the steps of the original workflow using the same
  analysis settings. It has not yet been re-run from start to finish on the
  full TCGA and METABRIC data. Database and package
  changes, or sample ordering in a new API response, can affect exact results.
  The report uses the successful original analysis outputs.

## References

See the Harvard-style references in the written report for the cohort and
methodological publications. Generative AI assistance is declared in the report.
