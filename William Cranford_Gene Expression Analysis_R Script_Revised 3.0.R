# ANAT40040 - Assignment 2: Gene Expression Analysis and Interpretation
# William Cranford
# Revised 3.0
#
# Research question: How does gene expression differ between breast tumours
# with and without ERBB2 copy-number gain?
#
# The script follows the workflow from Practicals 2 and 3 (metadata, filtering,
# DESeq2, VST and pathway enrichment), followed by survival analysis and
# validation in METABRIC.
#
# Run from the project directory, which must contain the TCGA clinical TSV
# (see William Cranford_Gene Expression Analysis_README_Revised 3.0.md). The download is skipped if TCGA_expression_matrix.rds and
# TCGA_metadata.rds already exist.
#
# Molecular profiles are retrieved through the cBioPortal API, rather than
# from the study archive. Clinical data come from the study TSV export.
#
# "Amplified" follows the assignment's definition (CNA > 0), so it includes both
# low-level gain (+1) and high-level amplification (+2). The rounded RSEM
# estimates are not raw read counts, so the DESeq2 results are exploratory.

# ============================================================
# 0. Packages and clinical data
# ============================================================

cran_packages <- c("httr", "jsonlite", "ggplot2", "ggrepel", "pheatmap",
                   "survival", "glmnet", "purrr", "dplyr")
bioc_packages <- c("DESeq2", "AnnotationDbi", "org.Hs.eg.db",
                   "SummarizedExperiment", "clusterProfiler",
                   "enrichplot", "ReactomePA")

is_missing <- \(pkg) !requireNamespace(pkg, quietly = TRUE) # TRUE if a package is not installed.

for (pkg in cran_packages) {
  if (is_missing(pkg)) install.packages(pkg, Ncpus = 1)
}
if (is_missing("BiocManager")) install.packages("BiocManager")
for (pkg in bioc_packages) {
  if (is_missing(pkg)) BiocManager::install(pkg, update = FALSE, ask = FALSE, Ncpus = 1)
}

# These minimum versions support list_rbind() and case_when(.default = ...).
if (packageVersion("purrr") < "1.0.0" || packageVersion("dplyr") < "1.1.0") {
  stop("Update purrr (>= 1.0.0) and dplyr (>= 1.1.0), then restart R.")
}

library(DESeq2) # Differential expression.
library(clusterProfiler) # GO and KEGG enrichment.
library(enrichplot) # Enrichment dot plots.
library(org.Hs.eg.db) # Human gene annotation.
library(survival) # Survival analysis.
library(glmnet) # LASSO regression.
library(httr) # API requests.
library(jsonlite) # Reading JSON.
library(ggplot2) # Data visualisation.
library(ggrepel) # Non-overlapping plot labels.
library(pheatmap) # Heatmaps.
library(purrr) # Functional programming.
library(dplyr) # Data manipulation (loaded last, as Bioconductor also has select(), filter() and count()).

set.seed(42) # Reproducible results.
api <- "https://www.cbioportal.org/api"
study <- "brca_tcga_pan_can_atlas_2018"

clinical_files <- list.files(
  pattern = "^brca_tcga_pan_can_atlas_2018_clinical_data.*\\.tsv$") # Finding the clinical export.
if (length(clinical_files) == 0) {
  stop("Place brca_tcga_pan_can_atlas_2018_clinical_data.tsv in the project directory.")
}

clinical <- read.delim(clinical_files[1], check.names = FALSE, stringsAsFactors = FALSE,
                       na.strings = c("NA", "", "[Not Available]"))

stopifnot(all(c("Sample ID", "Patient ID", "Overall Survival (Months)",
                "Overall Survival Status") %in% names(clinical)),
          !anyDuplicated(clinical$`Sample ID`)) # Validate the columns and sample IDs.

# Sends a request to cBioPortal, retrying if the connection fails.
api_post <- function(endpoint, body, query = list(), timeout_seconds = 300) {
  response <- RETRY("POST", paste0(api, endpoint), body = body, query = query,
                    encode = "json", timeout(timeout_seconds), times = 3,
                    terminate_on = c(400, 401, 403, 404))
  stop_for_status(response) # Stop if the request was unsuccessful.
  fromJSON(content(response, as = "text", encoding = "UTF-8"))
}

# Lists the molecular profiles available for a study.
get_profiles <- function(study_id) {
  response <- GET(paste0(api, "/studies/", study_id, "/molecular-profiles"), timeout(120))
  stop_for_status(response)
  fromJSON(content(response, as = "text", encoding = "UTF-8"))
}

# ============================================================
# 1. Download and prepare the TCGA data
# ============================================================

if (file.exists("TCGA_expression_matrix.rds") && file.exists("TCGA_metadata.rds")) {

  expression_matrix <- readRDS("TCGA_expression_matrix.rds") # Reusing the prepared data.
  metadata <- as.data.frame(readRDS("TCGA_metadata.rds"))

} else {

  profiles <- get_profiles(study)
  rna_profile <- paste0(study, "_rna_seq_v2_mrna")
  cna_profile <- paste0(study, "_gistic")
  stopifnot(all(c(rna_profile, cna_profile) %in% profiles$molecularProfileId)) # Validate profiles.

  # ERBB2 has the Entrez ID 2064. "ALL" also returns tumours without a gain.
  cna_ERBB2 <- api_post(
    paste0("/molecular-profiles/", cna_profile, "/discrete-copy-number/fetch"),
    body = list(entrezGeneIds = list(2064L), sampleListId = paste0(study, "_all")),
    query = list(discreteCopyNumberEventType = "ALL")) |>
    filter(alteration %in% -2:2) # Keeping known CNA values.

  stopifnot(!anyDuplicated(cna_ERBB2$sampleId)) # Validate one CNA value per sample.
  saveRDS(cna_ERBB2, "TCGA_ERBB2_CNA.rds")
  print(table(cna_ERBB2$alteration))

  # Downloading 10 samples at a time. Each batch is saved, so an interrupted
  # download can be resumed.
  sample_ids <- unique(cna_ERBB2$sampleId)
  batches <- split(sample_ids, ceiling(seq_along(sample_ids) / 10))
  dir.create("TCGA_RNA_batches", showWarnings = FALSE)
  batch_files <- file.path("TCGA_RNA_batches", sprintf("batch_%03d.rds", seq_along(batches)))
  rna_columns <- c("entrezGeneId", "sampleId", "value")
  gene_ids <- character()
  rna_sample_ids <- character()

  for (i in seq_along(batches)) {
    rna_batch <- NULL

    if (file.exists(batch_files[i])) {
      saved_batch <- readRDS(batch_files[i])
      if (is.data.frame(saved_batch) && all(rna_columns %in% names(saved_batch)) &&
          all(saved_batch$sampleId %in% batches[[i]])) {
        rna_batch <- saved_batch # Only reusing a batch with the expected columns and samples.
      }
    }

    if (is.null(rna_batch)) {
      cat("RNA batch", i, "of", length(batches), "\n")
      result <- api_post(
        paste0("/molecular-profiles/", rna_profile, "/molecular-data/fetch"),
        body = list(sampleIds = as.list(batches[[i]])))

      if (is.data.frame(result) && nrow(result) > 0) {
        rna_batch <- result[, rna_columns]
      } else if (length(result) == 0) {
        rna_batch <- data.frame(entrezGeneId = integer(), sampleId = character(),
                                value = numeric()) # No RNA data for these samples.
      } else {
        stop("Unexpected RNA response in batch ", i)
      }
      saveRDS(rna_batch, batch_files[i])
    }

    gene_ids <- union(gene_ids, as.character(rna_batch$entrezGeneId))
    rna_sample_ids <- union(rna_sample_ids, as.character(rna_batch$sampleId)) # Keeping the API order.
  }

  gene_ids <- as.character(sort(as.integer(gene_ids)))
  common_samples <- intersect(rna_sample_ids, cna_ERBB2$sampleId) # Samples with both RNA and CNA data.
  stopifnot(length(gene_ids) > 0, length(common_samples) > 0)

  # Filling the matrix one batch at a time, since the combined long data has
  # around 20 million rows.
  expression_matrix <- matrix(NA_real_, nrow = length(gene_ids), ncol = length(common_samples),
                              dimnames = list(gene_ids, common_samples)) # Genes in rows, samples in columns.

  for (batch_file in batch_files) {
    rna_batch <- readRDS(batch_file) |>
      filter(sampleId %in% common_samples)
    stopifnot(!anyDuplicated(rna_batch[, c("entrezGeneId", "sampleId")])) # Validate unique values.

    gene_rows <- match(as.character(rna_batch$entrezGeneId), gene_ids)
    sample_columns <- match(rna_batch$sampleId, common_samples)
    expression_matrix[cbind(gene_rows, sample_columns)] <- as.numeric(rna_batch$value)
  }

  metadata <- data.frame(
    Sample_ID = common_samples,
    ERBB2_CNA = cna_ERBB2$alteration[match(common_samples, cna_ERBB2$sampleId)],
    row.names = common_samples)
}

# Matching the metadata rows to the expression columns.
stopifnot("ERBB2_CNA" %in% names(metadata))
if ("Sample_ID" %in% names(metadata)) {
  rownames(metadata) <- as.character(metadata$Sample_ID)
} else {
  metadata$Sample_ID <- rownames(metadata)
}
stopifnot(!anyDuplicated(rownames(metadata)),
          all(colnames(expression_matrix) %in% rownames(metadata)))
metadata <- metadata[colnames(expression_matrix), , drop = FALSE] # Same order as the expression data.

stopifnot(!anyNA(metadata$ERBB2_CNA),
          all(metadata$ERBB2_CNA %in% -2:2)) # A missing CNA must not be counted as non-amplified.

metadata <- metadata |>
  mutate(Group = factor(ifelse(ERBB2_CNA > 0, "Amplified", "Non_amplified"),
                        levels = c("Non_amplified", "Amplified"))) # Non-amplified is the reference group.

stopifnot(is.matrix(expression_matrix),
          !anyDuplicated(rownames(expression_matrix)),
          !anyDuplicated(colnames(expression_matrix)),
          identical(colnames(expression_matrix), rownames(metadata)),
          all(is.finite(expression_matrix)),
          all(expression_matrix >= 0)) # Validate the data before fitting DESeq2.

print(dim(expression_matrix))
print(table(metadata$Group))
print(summary(as.vector(expression_matrix)))

if (!all(colnames(expression_matrix) %in% clinical$`Sample ID`)) {
  warning("Some expression samples lack a clinical record; they are excluded from survival only.")
}

saveRDS(expression_matrix, "TCGA_expression_matrix.rds")
saveRDS(metadata, "TCGA_metadata.rds")
write.csv(metadata, "TCGA_metadata.csv", row.names = FALSE)

# ============================================================
# 2. Differential expression (DESeq2)
# ============================================================

# As in Practical 3, keep genes with a rounded value of at least 10 in at least
# 3 samples.
count_matrix <- round(expression_matrix) # DESeq2 needs whole numbers.
smallestGroupSize <- 3
keep <- rowSums(count_matrix >= 10) >= smallestGroupSize
count_matrix <- count_matrix[keep, , drop = FALSE] # Removing very sparse genes.

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = metadata, design = ~ Group)
dds <- DESeq(dds) # Normalising and fitting the model.
res <- results(dds, contrast = c("Group", "Amplified", "Non_amplified")) # Positive = higher in amplified.

results_df <- as.data.frame(res)
results_df$Entrez_ID <- rownames(results_df)

significant <- results_df |>
  filter(padj < 0.05) # Adjusted p-value below 0.05 (also removes missing values).
upregulated <- significant |> filter(log2FoldChange > 0) # Higher in amplified tumours.
downregulated <- significant |> filter(log2FoldChange < 0) # Lower in amplified tumours.

top10 <- significant |>
  arrange(desc(abs(log2FoldChange))) |>
  head(10) # The ten largest significant changes.

write.csv(results_df, "TCGA_DE_results.csv", row.names = FALSE)
write.csv(top10, "TCGA_top10_genes.csv", row.names = FALSE)
saveRDS(dds, "TCGA_DESeq2_object.rds")

de_summary <- capture.output({
  cat("Original genes:", nrow(expression_matrix), "\n")
  cat("Retained genes:", nrow(count_matrix), "\n")
  cat("Removed genes:", sum(!keep), "\n\n")
  print(table(metadata$Group))
  print(summary(res))
  cat("Significant genes:", nrow(significant), "\n")
  cat("Upregulated:", nrow(upregulated), "\n")
  cat("Downregulated:", nrow(downregulated), "\n")
  print(top10)
})
writeLines(de_summary, "TCGA_analysis_summary.txt")

rm(count_matrix, expression_matrix) # Freeing memory.
invisible(gc())

# ============================================================
# 3. Visualising gene expression
# ============================================================

# Adding gene symbols. Entrez IDs remain the main identifier, so genes without a
# symbol are not lost.
results_df <- results_df |>
  mutate(Gene = unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = Entrez_ID,
                                             column = "SYMBOL", keytype = "ENTREZID",
                                             multiVals = "first")),
         Label = ifelse(is.na(Gene), Entrez_ID, Gene), # Entrez ID if there is no symbol.
         Category = case_when(padj < 0.05 & log2FoldChange >= 1 ~ "Upregulated",
                              padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated",
                              .default = "Other")) # Other includes significant smaller changes.

top10_annotated <- results_df[match(top10$Entrez_ID, results_df$Entrez_ID), ] # Same order as top10.
write.csv(results_df, "TCGA_DE_annotated.csv", row.names = FALSE)
write.csv(top10_annotated, "TCGA_top10_annotated.csv", row.names = FALSE)

vsd <- vst(dds, blind = FALSE) # Variance-stabilised expression for the plots and survival model.
vst_matrix <- SummarizedExperiment::assay(vsd)
saveRDS(vsd, "TCGA_VST.rds")

group_colours <- c("Non_amplified" = "#2874A6", # Blue for non-amplified tumours.
                   "Amplified" = "#C0392B") # Red for amplified tumours.

# Volcano plot, highlighting the ten largest significant changes.
volcano_data <- results_df |>
  filter(!is.na(padj)) |>
  mutate(minus_log10_p = -log10(pmax(padj, .Machine$double.xmin))) # Avoids infinite values when p = 0.

highlight <- volcano_data[match(top10_annotated$Entrez_ID, volcano_data$Entrez_ID), ]
ERBB2 <- volcano_data |> filter(Entrez_ID == "2064") # ERBB2, for reference.
stopifnot(nrow(highlight) == 10, !anyNA(highlight$Entrez_ID),
          nrow(ERBB2) == 1) # Validate the labelled genes.
volcano_labels <- rbind(highlight, ERBB2)

volcano <- ggplot(volcano_data, aes(x = log2FoldChange, y = minus_log10_p, color = Category)) +
  geom_point(alpha = 0.55, size = 1.2) + # One point per gene.
  geom_point(data = highlight, shape = 21, color = "black",
             fill = "gold", size = 3) + # The ten largest changes.
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") + # Two-fold change.
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + # Significance threshold.
  geom_text_repel(data = volcano_labels, aes(label = Label),
                  color = "black", size = 3.5, max.overlaps = Inf, seed = 42) + # Gene names.
  scale_color_manual(values = c("Downregulated" = "#2874A6",
                                "Upregulated" = "#C0392B",
                                "Other" = "grey70")) +
  labs(title = "Differential gene expression",
       subtitle = "ERBB2-amplified versus non-amplified tumours",
       x = "Log2 fold change",
       y = "-Log10 adjusted p-value",
       color = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave("TCGA_volcano_revised.png", volcano, width = 10, height = 7, dpi = 300)

# PCA of the 500 most variable genes, as in the practical.
pca_data <- plotPCA(vsd, intgroup = "Group", ntop = 500, returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"), 1) # Variance explained by each component.

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 2, alpha = 0.65) + # One point per tumour.
  scale_color_manual(values = group_colours) +
  labs(title = "Principal Component Analysis",
       x = paste0("PC1 (", percentVar[1], "%)"),
       y = paste0("PC2 (", percentVar[2], "%)"),
       color = "ERBB2 CNA") +
  theme_bw(base_size = 12)
ggsave("TCGA_PCA.png", pca_plot, width = 9, height = 6, dpi = 300)

# Heatmap of the 20 genes with the lowest adjusted p-values.
heatmap_genes <- significant |>
  arrange(padj) |>
  head(20) |>
  pull(Entrez_ID)

heatmap_matrix <- vst_matrix[heatmap_genes, , drop = FALSE]
rownames(heatmap_matrix) <- make.unique(
  results_df$Label[match(heatmap_genes, results_df$Entrez_ID)]) # Showing gene names instead of IDs.

annotation_col <- data.frame(Group = metadata$Group, row.names = rownames(metadata))

pheatmap(heatmap_matrix,
         scale = "row", # Colours show relative differences within each gene.
         show_colnames = FALSE,
         cluster_rows = TRUE, cluster_cols = TRUE,
         annotation_col = annotation_col,
         annotation_colors = list(Group = group_colours),
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         main = "Top 20 genes by adjusted p-value",
         filename = "TCGA_heatmap.png", width = 10, height = 6)

visual_summary <- capture.output({
  cat("Annotated genes:", sum(!is.na(results_df$Gene)), "\n")
  print(top10_annotated)
  cat("\nPCA variance explained (%):\n")
  print(percentVar)
})
writeLines(visual_summary, "TCGA_visualisation_summary.txt")

# ============================================================
# 4. Pathway enrichment
# ============================================================

dir.create("TCGA_enrichment", showWarnings = FALSE)

# The background is every gene with a valid adjusted p-value, not every human
# gene. The two-fold threshold focuses the analysis on larger changes.
universe <- results_df |> filter(!is.na(padj)) |> pull(Entrez_ID) |> unique()
DE_over <- upregulated |> filter(log2FoldChange >= 1) |> pull(Entrez_ID) |> unique()
DE_under <- downregulated |> filter(log2FoldChange <= -1) |> pull(Entrez_ID) |> unique()

GO_analysis <- function(gene_ids) { # GO Biological Process terms.
  enrichGO(gene = gene_ids, universe = universe, OrgDb = org.Hs.eg.db,
           keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
           pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
}

KEGG_analysis <- function(gene_ids) { # KEGG pathways.
  enrichKEGG(gene = gene_ids, universe = universe, organism = "hsa",
             pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
}

Reactome_analysis <- function(gene_ids) { # Reactome pathways.
  ReactomePA::enrichPathway(gene = gene_ids, universe = universe, organism = "human",
                            pAdjustMethod = "BH", pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05, readable = TRUE)
}

enrichment <- list(
  GO_upregulated = GO_analysis(DE_over),
  GO_downregulated = GO_analysis(DE_under),
  KEGG_upregulated = KEGG_analysis(DE_over),
  KEGG_downregulated = KEGG_analysis(DE_under),
  Reactome_upregulated = Reactome_analysis(DE_over),
  Reactome_downregulated = Reactome_analysis(DE_under),
  GO_up_FDR_only = GO_analysis(upregulated$Entrez_ID), # Repeating GO without the two-fold threshold.
  GO_down_FDR_only = GO_analysis(downregulated$Entrez_ID))
saveRDS(enrichment, "TCGA_enrichment/enrichment_objects.rds")

pathway_tables <- purrr::map(enrichment, \(x) {
  if (is.null(x)) data.frame() else as.data.frame(x)
}) # One table per analysis, empty if nothing was returned.

purrr::iwalk(pathway_tables, \(pathways, name) {
  write.csv(pathways, file.path("TCGA_enrichment", paste0(name, ".csv")), row.names = FALSE)

  if (nrow(pathways) > 0) {
    pathway_plot <- enrichplot::dotplot(enrichment[[name]], showCategory = 10) +
      ggtitle(gsub("_", " ", name)) +
      theme_bw(base_size = 11)
    ggsave(file.path("TCGA_enrichment", paste0(name, ".png")),
           pathway_plot, width = 10, height = 7, dpi = 300)
  }
}) # Saving a table and dot plot for each analysis.

enrichment_summary <- capture.output({
  cat("Background genes:", length(universe), "\n")
  cat("Upregulated genes (FDR + fold change):", length(DE_over), "\n")
  cat("Downregulated genes (FDR + fold change):", length(DE_under), "\n")
  purrr::iwalk(pathway_tables, \(pathways, name) {
    cat("\n==========", name, "==========\n")
    cat("Enriched terms:", nrow(pathways), "\n")
    if (nrow(pathways) > 0) {
      print(head(pathways[, c("ID", "Description", "GeneRatio", "p.adjust", "Count")], 10))
    }
  })
})
writeLines(enrichment_summary, "TCGA_enrichment/enrichment_summary.txt")

# Drug ADME genes from the TCGA Reactome results, chosen before looking at METABRIC.
adme_genes <- c("ABCC2", "CYP2C9", "UGT1A6", "UGT2A1",
                "UGT3A2", "GLYATL2", "GLYATL3", "SLC28A2")
adme_results <- results_df |> filter(Gene %in% adme_genes)

# ============================================================
# 5. Survival analysis (LASSO Cox regression)
# ============================================================

dir.create("TCGA_survival", showWarnings = FALSE)

selected_genes <- results_df |>
  filter(padj < 0.05, abs(log2FoldChange) >= 1) |>
  pull(Entrez_ID) |>
  intersect(rownames(vst_matrix)) # Significant genes with at least a two-fold change.

common_samples <- intersect(colnames(vst_matrix), clinical$`Sample ID`)
clinical_matched <- clinical[match(common_samples, clinical$`Sample ID`), ]

survival_data <- data.frame(
  Sample_ID = common_samples,
  Patient_ID = clinical_matched$`Patient ID`,
  Time = as.numeric(clinical_matched$`Overall Survival (Months)`),
  Event = case_when(clinical_matched$`Overall Survival Status` == "1:DECEASED" ~ 1,
                    clinical_matched$`Overall Survival Status` == "0:LIVING" ~ 0)) # Otherwise NA.

valid <- complete.cases(survival_data) & is.finite(survival_data$Time) &
  survival_data$Time > 0 # Known outcome and a positive survival time.
survival_data <- survival_data |> filter(valid)
stopifnot(!anyDuplicated(survival_data$Patient_ID)) # Validate one row per patient.

X <- t(vst_matrix[selected_genes, survival_data$Sample_ID, drop = FALSE]) # Patients in rows, genes in columns.
Y <- Surv(survival_data$Time, survival_data$Event)
stopifnot(identical(rownames(X), survival_data$Sample_ID), all(is.finite(X)))

# Splitting patients 80:20, keeping the same proportion of deaths in both sets.
# The genes were selected using all TCGA patients, so the test set is an internal
# check rather than a fully independent validation.
set.seed(42) # Reproducible split.
train_index <- purrr::map(c(0, 1), \(status) {
  ids <- which(survival_data$Event == status)
  sample(ids, floor(0.8 * length(ids)))
}) |>
  unlist() |>
  sort()
test_index <- setdiff(seq_len(nrow(X)), train_index)

variable_genes <- apply(X[train_index, , drop = FALSE], 2, sd) > 0
X <- X[, variable_genes, drop = FALSE] # Removing genes that do not vary in the training set.

X_train <- X[train_index, , drop = FALSE]
X_test <- X[test_index, , drop = FALSE]
Y_train <- Y[train_index]
train_data <- survival_data[train_index, ]
test_data <- survival_data[test_index, ]

fold_id <- integer(nrow(X_train))
for (status in c(0, 1)) {
  ids <- which(train_data$Event == status)
  fold_id[ids] <- sample(rep(1:5, length.out = length(ids)))
} # Five folds, each with a similar proportion of deaths.

set.seed(42)
cv_model <- cv.glmnet(x = X_train, y = Y_train, family = "cox",
                      alpha = 1, # LASSO penalty.
                      foldid = fold_id, type.measure = "deviance", standardize = TRUE)

best_lambda <- cv_model$lambda.min # Penalty with the lowest cross-validation error.
coefficients <- as.matrix(coef(cv_model, s = "lambda.min"))
nonzero <- coefficients[, 1] != 0 # Genes kept by the model.

lasso_genes <- data.frame(
  Entrez_ID = rownames(coefficients)[nonzero],
  Coefficient = coefficients[nonzero, 1],
  Hazard_Ratio = exp(coefficients[nonzero, 1])) |>
  mutate(Gene = results_df$Gene[match(Entrez_ID, results_df$Entrez_ID)]) |>
  arrange(desc(abs(Coefficient))) # Largest effects first.

risk_score <- function(genes) { # Predicted risk for each patient.
  as.numeric(predict(cv_model, newx = genes, s = "lambda.min", type = "link"))
}
train_data$Risk_Score <- risk_score(X_train)
test_data$Risk_Score <- risk_score(X_test)

c_index <- function(data) { # reverse = TRUE because a higher risk means shorter survival.
  concordance(Surv(Time, Event) ~ Risk_Score, data = data, reverse = TRUE)$concordance
}
train_cindex <- c_index(train_data)
test_cindex <- c_index(test_data)

png("TCGA_survival/LASSO_cross_validation.png", width = 2400, height = 1800, res = 300)
plot(cv_model)
title("Cross-validation of LASSO Cox Model", line = 3)
dev.off()

# Splitting the test patients by the median risk of the training patients.
risk_threshold <- median(train_data$Risk_Score)
test_data <- test_data |>
  mutate(Risk_Group = factor(ifelse(Risk_Score > risk_threshold, "High risk", "Low risk"),
                             levels = c("Low risk", "High risk")))
logrank_p <- NA_real_ # Stays NA if there is only one risk group.

png("TCGA_survival/Kaplan_Meier_test_set.png", width = 2400, height = 1800, res = 300)
if (n_distinct(test_data$Risk_Group) == 2) {
  km_fit <- survfit(Surv(Time, Event) ~ Risk_Group, data = test_data)
  logrank <- survdiff(Surv(Time, Event) ~ Risk_Group, data = test_data)
  logrank_p <- pchisq(logrank$chisq, df = 1, lower.tail = FALSE)

  plot(km_fit, col = c("#0072B2", "#D55E00"), lwd = 3,
       conf.int = FALSE, mark.time = TRUE,
       xlab = "Overall survival (months)",
       ylab = "Survival probability",
       main = "Overall Survival by Predicted Risk",
       ylim = c(0, 1))
  legend("topright", legend = c("Low risk", "High risk"),
         col = c("#0072B2", "#D55E00"), lwd = 3, bty = "n")
  legend("bottomleft", legend = paste("Log-rank p =", format.pval(logrank_p, digits = 3)),
         bty = "n")
} else {
  plot.new()
  title("Model did not produce two distinct risk groups")
}
dev.off()

write.csv(lasso_genes, "TCGA_survival/LASSO_selected_genes.csv", row.names = FALSE)
write.csv(train_data, "TCGA_survival/Training_risk_scores.csv", row.names = FALSE)
write.csv(test_data, "TCGA_survival/Test_risk_scores.csv", row.names = FALSE)
write.csv(adme_results, "TCGA_survival/Drug_ADME_gene_results.csv", row.names = FALSE)
saveRDS(cv_model, "TCGA_survival/LASSO_Cox_model.rds")

survival_summary <- capture.output({
  cat("LASSO COX SURVIVAL ANALYSIS\n")
  cat("Candidate genes:", length(selected_genes), "\n")
  cat("Model input genes:", ncol(X_train), "\n")
  cat("Matched samples:", length(common_samples), "\n")
  cat("Eligible patients:", nrow(survival_data), "\n")
  cat("Excluded patients:", sum(!valid), "\n")
  cat("Total deaths:", sum(survival_data$Event), "\n")
  cat("Training patients:", nrow(train_data), "\n")
  cat("Training deaths:", sum(train_data$Event), "\n")
  cat("Testing patients:", nrow(test_data), "\n")
  cat("Testing deaths:", sum(test_data$Event), "\n")
  cat("Optimal lambda:", best_lambda, "\n")
  cat("Lambda 1SE:", cv_model$lambda.1se, "\n") # A more conservative penalty, for comparison.
  cat("Selected genes:", nrow(lasso_genes), "\n")
  cat("Genes at lambda 1SE:",
      sum(as.matrix(coef(cv_model, s = "lambda.1se")) != 0), "\n")
  cat("Training C-index:", train_cindex, "\n")
  cat("Testing C-index:", test_cindex, "\n")
  cat("Log-rank p-value:", logrank_p, "\n")
  print(table(test_data$Risk_Group))
  print(lasso_genes)
  print(adme_results)
})
writeLines(survival_summary, "TCGA_survival/Survival_analysis_summary.txt")

# ============================================================
# 6. Independent validation in METABRIC
# ============================================================

dir.create("METABRIC_validation", showWarnings = FALSE)
study <- "brca_metabric"

# ABCC2 (drug transport) and UGT3A2 (drug metabolism) are the two primary genes,
# chosen from the TCGA results. ERBB2 is a positive control and the others are
# exploratory.
genes <- c(ERBB2 = 2064, ABCC2 = 1244, CYP2C9 = 1559, SLC28A2 = 9153,
           UGT2A1 = 10941, UGT1A6 = 54578, UGT3A2 = 167127,
           GLYATL2 = 219970, GLYATL3 = 389396) # Entrez IDs.
primary_genes <- c("ABCC2", "UGT3A2")

profiles <- get_profiles(study)
rna_profile <- paste0(study, "_mrna")
stopifnot(rna_profile %in% profiles$molecularProfileId)

cna_candidates <- profiles |>
  filter(molecularAlterationType == "COPY_NUMBER_ALTERATION", datatype == "DISCRETE") |>
  pull(molecularProfileId)
cna_profile <- intersect(paste0(study, c("_cna", "_gistic")), cna_candidates)
if (length(cna_profile) == 0) cna_profile <- cna_candidates # Otherwise use any discrete CNA profile.
stopifnot(length(cna_profile) > 0)
cna_profile <- cna_profile[1]

cna <- api_post(
  paste0("/molecular-profiles/", cna_profile, "/discrete-copy-number/fetch"),
  body = list(entrezGeneIds = list(2064L), sampleListId = paste0(study, "_all")),
  query = list(discreteCopyNumberEventType = "ALL"))

metabric_metadata <- data.frame(Sample_ID = cna$sampleId,
                                Patient_ID = cna$patientId,
                                ERBB2_CNA = as.numeric(cna$alteration)) |>
  filter(!is.na(Sample_ID), !is.na(Patient_ID), ERBB2_CNA %in% -2:2) |>
  mutate(Group = ifelse(ERBB2_CNA > 0, "Amplified", "Non-amplified")) # Same groups as TCGA.

stopifnot(!anyDuplicated(metabric_metadata$Sample_ID),
          !anyDuplicated(metabric_metadata$Patient_ID)) # Validate one sample per patient.
print(table(metabric_metadata$ERBB2_CNA))

# METABRIC contains log2 microarray intensities rather than read counts. If a
# request fails, the error is recorded and the other genes are still downloaded.
metabric_results <- purrr::imap(genes, \(entrez_id, gene) {
  cat("Downloading", gene, "from METABRIC\n")
  tryCatch(
    api_post(paste0("/molecular-profiles/", rna_profile, "/molecular-data/fetch"),
             body = list(entrezGeneIds = list(as.integer(entrez_id)),
                         sampleListId = paste0(study, "_all")),
             timeout_seconds = 120),
    error = function(e) e)
})

retrieved <- purrr::map_lgl(metabric_results, \(x) is.data.frame(x) && nrow(x) > 0)

coverage <- data.frame(
  Gene = names(genes),
  Records = purrr::map_int(metabric_results,
                           \(x) if (is.data.frame(x)) nrow(x) else 0L),
  Status = purrr::map_chr(metabric_results, \(x) {
    if (inherits(x, "error")) conditionMessage(x)
    else if (is.data.frame(x) && nrow(x) > 0) "Retrieved"
    else "No expression records returned"
  }),
  row.names = NULL) # Recording which genes were found.
write.csv(coverage, "METABRIC_validation/Gene_coverage.csv", row.names = FALSE)
stopifnot(any(retrieved))

expression_long <- purrr::imap(metabric_results[retrieved], \(x, gene) {
  data.frame(Sample_ID = x$sampleId, Gene = gene, Expression = as.numeric(x$value))
}) |>
  purrr::list_rbind() # One row per sample and gene.
stopifnot(!anyDuplicated(expression_long[, c("Sample_ID", "Gene")]))

validation_data <- merge(expression_long, metabric_metadata, by = "Sample_ID") |>
  filter(is.finite(Expression)) |>
  mutate(Group = factor(Group, levels = c("Non-amplified", "Amplified")))

# Compares one gene between the two groups using Welch's t-test, which allows
# for different variances.
validate_gene <- function(gene) {
  gene_data <- validation_data |> filter(Gene == gene)
  amplified <- gene_data$Expression[gene_data$Group == "Amplified"]
  non_amplified <- gene_data$Expression[gene_data$Group == "Non-amplified"]

  result <- data.frame(
    Gene = gene,
    Role = case_when(gene == "ERBB2" ~ "Positive control",
                     gene %in% primary_genes ~ "Primary validation",
                     .default = "Exploratory"),
    N_Amplified = length(amplified), N_NonAmplified = length(non_amplified),
    Mean_Amplified = NA_real_, Mean_NonAmplified = NA_real_,
    Log2_Intensity_Difference = NA_real_, CI_Lower = NA_real_,
    CI_Upper = NA_real_, P_value = NA_real_) # Stays NA if the gene cannot be tested.

  if (length(amplified) >= 2 && length(non_amplified) >= 2) {
    result$Mean_Amplified <- mean(amplified)
    result$Mean_NonAmplified <- mean(non_amplified)
    result$Log2_Intensity_Difference <- mean(amplified) - mean(non_amplified)

    test <- tryCatch(t.test(amplified, non_amplified), error = function(e) NULL)
    if (!is.null(test)) {
      result$CI_Lower <- test$conf.int[1]
      result$CI_Upper <- test$conf.int[2]
      result$P_value <- test$p.value
    }
  }
  return(result)
}

validation_results <- purrr::map(names(genes), validate_gene) |>
  purrr::list_rbind() # One row per gene.

# Holm correction for the two primary genes and Benjamini-Hochberg across all
# eight ADME genes. ERBB2 is assessed separately.
adme_index <- validation_results$Gene != "ERBB2"
primary_index <- validation_results$Gene %in% primary_genes

validation_results$FDR_ADME <- NA_real_
validation_results$FDR_ADME[adme_index] <- p.adjust(
  validation_results$P_value[adme_index], method = "BH", n = 8)
validation_results$Holm_Primary <- NA_real_
validation_results$Holm_Primary[primary_index] <- p.adjust(
  validation_results$P_value[primary_index], method = "holm", n = 2)

validation_results <- validation_results |>
  mutate(Significant = case_when(Gene %in% primary_genes ~ Holm_Primary < 0.05,
                                 Gene == "ERBB2" ~ P_value < 0.05,
                                 .default = FDR_ADME < 0.05),
         Validation = case_when(is.na(P_value) ~ "Not evaluable",
                                Log2_Intensity_Difference > 0 & Significant ~ "Reproduced",
                                .default = "Not reproduced")) |> # Higher in amplified tumours and significant.
  select(-Significant)

validation_plot <- ggplot(validation_data, aes(x = Group, y = Expression, fill = Group)) +
  geom_boxplot(outlier.alpha = 0.2, width = 0.65) + # Expression in each group.
  facet_wrap(~ Gene, scales = "free_y", ncol = 3) + # One panel per gene, each with its own scale.
  scale_fill_manual(values = c("Non-amplified" = "#0072B2", "Amplified" = "#D55E00")) +
  labs(title = "Independent Validation in METABRIC",
       subtitle = "ERBB2 copy-number status and ADME gene expression",
       x = NULL,
       y = "Log2 microarray expression intensity") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold"))
ggsave("METABRIC_validation/METABRIC_gene_expression.png", validation_plot,
       width = 12, height = 10, dpi = 300)

# The primary genes at each copy-number level, separating gain from amplification.
dose_data <- validation_data |> filter(Gene %in% primary_genes)

if (nrow(dose_data) > 0) {
  dose_plot <- ggplot(dose_data, aes(x = factor(ERBB2_CNA), y = Expression,
                                     fill = factor(ERBB2_CNA))) +
    geom_boxplot(outlier.alpha = 0.2) + # Expression at each copy-number level.
    facet_wrap(~ Gene, scales = "free_y") +
    labs(title = "Drug Metabolism Genes by ERBB2 Copy Number",
         x = "ERBB2 copy-number alteration",
         y = "Log2 microarray expression intensity") +
    theme_bw(base_size = 13) +
    theme(legend.position = "none")
  ggsave("METABRIC_validation/METABRIC_copy_number.png", dose_plot,
         width = 10, height = 5, dpi = 300)

  dose_means <- dose_data |>
    group_by(Gene, ERBB2_CNA) |>
    summarise(Expression = mean(Expression),
              .groups = "drop") |> # Mean expression at each copy-number level.
    arrange(ERBB2_CNA, Gene)
  write.csv(dose_means, "METABRIC_validation/Copy_number_group_means.csv", row.names = FALSE)
}

write.csv(validation_results, "METABRIC_validation/METABRIC_validation_results.csv",
          row.names = FALSE)
write.csv(validation_data, "METABRIC_validation/METABRIC_matched_data.csv", row.names = FALSE)
write.csv(metabric_metadata, "METABRIC_validation/METABRIC_CNA_metadata.csv", row.names = FALSE)

validation_summary <- capture.output({
  cat("METABRIC INDEPENDENT VALIDATION\n")
  cat("Expression profile:", rna_profile, "\n")
  cat("CNA profile:", cna_profile, "\n")
  cat("CNA-profiled patients:", nrow(metabric_metadata), "\n")
  cat("Matched expression patients:", n_distinct(validation_data$Patient_ID), "\n")
  print(coverage)
  print(table(metabric_metadata$ERBB2_CNA))
  print(validation_results[primary_index, ])
  print(validation_results)
})
writeLines(validation_summary, "METABRIC_validation/Validation_summary.txt")

writeLines(capture.output(sessionInfo()), "session_info.txt") # Recording the package versions.

# This consolidated script reproduces the settings from the original stages.
# Compare generated summaries with the reference results in the README.
cat("\nAnalysis complete. See the CSV, PNG and summary files in the project.\n")
