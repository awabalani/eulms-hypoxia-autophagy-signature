# ==============================================================================
# Hypoxia-Autophagy Gene Signature in Extra-Uterine Leiomyosarcoma
# Script 1: Data processing, batch correction, survival & metastasis modeling
#
# Data sources:
#   - GEO: GSE21050 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21050)
#   - TCGA: TCGA-SARC via GDC (https://portal.gdc.cancer.gov)
#   - GTEx: v10 (https://gtexportal.org)
#   - Hypoxia genes: MSigDB (https://www.gsea-msigdb.org)
#   - Autophagy genes: HADb v2.0 (http://autophagy.lu)
#
# Usage:
#   1. Set data_dir below to the folder containing downloaded input files
#   2. Run sequentially
# ==============================================================================

# --- USER CONFIGURATION ---
data_dir <- "data"  # Set this to your local data directory
# --------------------------

library(GEOquery)
library(limma)
library(dplyr)
library(stringr)

file_path <- file.path(data_dir, "GSE21050_series_matrix.txt")

gse21050 <- getGEO(filename = file_path, GSEMatrix = TRUE)
expression_data <- exprs(gse21050)
sample_info <- pData(gse21050)
sample_info <- sample_info %>% tibble::rownames_to_column("GSM_ID")

library(readxl)
supp_file <- file.path(data_dir, "supplementary.xlsx")
surv_data <- read_excel(supp_file)
lms_surv <- surv_data %>%
     filter(grepl("LMS", `Histology type`, ignore.case=TRUE))
lms_ids <- lms_surv$ID
matched <- lms_surv %>% left_join(sample_info, by = c("ID" = "GSM_ID"))
final_clinical <- matched %>%
    dplyr::select( ID, `Survival time (days)`, `Survival status`, `Histology type`, source_name_ch1, `metastasis:ch1`)
write.csv(final_clinical, "GSE21050_LMS_Clinical_WithSurvival.csv", row.names = FALSE)

good_samples <- final_clinical$`Survival time (days)` > 0
final_clinical <- final_clinical[good_samples, ]
matched_ids <- intersect(colnames(expression_data), final_clinical$ID)
expr_matched <- expression_data[, matched_ids]

library(hgu133plus2.db)
library(AnnotationDbi)

probe_ids <- rownames(expr_matched)
symbols <- AnnotationDbi::select(hgu133plus2.db, keys = probe_ids,
                columns = c("SYMBOL", "GENENAME"), keytype = "PROBEID")
hypoxia_genes <- read_excel(file.path(data_dir, "Hypoxia_genes.xlsx"))
autophagy_genes <- read.csv2(file.path(data_dir, "HADB.csv"))
hypoxia_symbols <- hypoxia_genes[["Gene ID"]]
autophagy_symbols <- autophagy_genes[["Gene.ID"]]
gene_panel <- union(hypoxia_symbols, autophagy_symbols)
filtered_panel <- gene_panel[gene_panel %in% symbols$SYMBOL]

library(WGCNA)

probe_ids <- rownames(expr_matched)
probe2gene <- symbols$SYMBOL[match(probe_ids, symbols$PROBEID)]
keep <- !is.na(probe2gene)
expr_matched_clean <- expr_matched[keep, ]
probe2gene_clean <- probe2gene[keep]

collapsed <- collapseRows(
  datET = as.matrix(expr_matched_clean),
  rowGroup = probe2gene_clean,                # Filtered!
  rowID = rownames(expr_matched_clean)        # Filtered!
)

expr_geo_correct_ID <- collapsed$datETcollapsed
lasso_geo_exp <-scale(t(log2(expr_geo_correct_ID)))

library(TCGAbiolinks)
library(SummarizedExperiment)

query_exp <- GDCquery(
 	project = "TCGA-SARC",
 	data.category = "Transcriptome Profiling",
       data.type = "Gene Expression Quantification",
       workflow.type = "STAR - Counts"
)
GDCdownload(query = query_exp)
tcga_exp_data <- GDCprepare(query = query_exp)
tcga_tpm <- assay(tcga_exp_data, "tpm_unstrand")
query_clin <- GDCquery(
  project = "TCGA-SARC",
  data.category = "Clinical",
  data.type = "Clinical Supplement"
)
GDCdownload(query_clin)
tcga_clin_data <- GDCprepare_clinic(query_clin, clinical.info = "patient")
clin <- colData(tcga_exp_data)
selected_columns <- c(
  "barcode",
  "patient",
  "tissue_or_organ_of_origin",
  "site_of_resection_or_biopsy",
  "days_to_last_follow_up",
  "gender",
  "vital_status",
  "days_to_death",
  "paper_histology",
  "paper_Tumor Site",
  "paper_OS status",
  "paper_OS days"
)
tcga_clin <- clin[, selected_columns]
write.csv(tcga_clin, "tcga_clin_selected.csv", row.names = FALSE)
tcga_clin <- read.csv2(file.path(data_dir, "tcga_clin_selected.csv"), sep = ",")
final_tcga_clinical <- tcga_clin[tcga_clin$paper_histology == "leiomyosarcoma - soft tissue", ]
final_tcga_clinical <- final_tcga_clinical[!is.na(final_tcga_clinical$paper_OS.status), ]
matched_barcodes <- final_tcga_clinical$barcode
tcga_expr_matched <- tcga_tpm[, colnames(tcga_tpm) %in% matched_barcodes]

library(biomaRt)

ensembl_ids <- sub("\\..*", "", rownames(tcga_expr_scaled))
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_map <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = ensembl_ids,
  mart = mart
)
expr_tcga_correct_ID <- tcga_expr_matched
rownames(expr_tcga_correct_ID) <- gene_map$hgnc_symbol[match(ensembl_ids, gene_map$ensembl_gene_id)]
expr_tcga_correct_ID <- expr_tcga_correct_ID[!is.na(rownames(expr_tcga_correct_ID)) & rownames(expr_tcga_correct_ID)!="", ]


##############################################################################


common_genes <- intersect(rownames(expr_tcga_correct_ID), rownames(expr_geo_correct_ID))
tcga_common <- expr_tcga_correct_ID[common_genes, , drop=FALSE]
geo_common  <- expr_geo_correct_ID[common_genes, , drop=FALSE]

tcga_common_log <- log2(tcga_common + 1)
geo_common_log  <- log2(geo_common + 1)

geo_status_vector <- as.vector(final_clinical$status)
tcga_status_vector <- as.vector(final_tcga_clinical$status)
geo_location_vector <- as.vector(final_clinical$source_name_ch1)
tcga_location_vector <- as.vector(final_tcga_clinical$site)
sample_meta <- data.frame(
    sample = c(rownames(lasso_geo_exp), rownames(lasso_tcga_exp)),
    batch = c(rep("GEO", nrow(lasso_geo_exp)), rep("TCGA", nrow(lasso_tcga_exp))),
    status = c(as.character(geo_status_vector), as.character(tcga_status_vector)),
    location = c(as.character(geo_location_vector), as.character(tcga_location_vector))
)
panel_genes <- filtered_panel[filtered_panel %in% rownames(geo_scaled)]

geo_panel <- geo_common_log[panel_genes, ]
tcga_panel <- tcga_common_log[panel_genes, ]
tcga_panel  <- tcga_panel [,final_tcga_clinical$barcode,drop=FALSE]
expr_combined <- cbind(geo_panel, tcga_panel)
batch <- c(rep("GEO", ncol(geo_panel)), rep("TCGA", ncol(tcga_panel)))
status_combined <- c(geo_status_vector, tcga_status_vector)
location_combined <- c(geo_location_vector, tcga_location_vector)
mod <- model.matrix(~ status_combined + location_combined)
expr_corrected <- ComBat(
    dat = expr_combined,
    batch = batch,
    mod = mod,         # Protect status/location
    par.prior = TRUE,
    ref.batch = "GEO"  # Only train correction on GEO
)
geo_corrected  <- expr_corrected[, batch == "GEO"]
tcga_corrected <- expr_corrected[, batch == "TCGA"]
lasso_geo_exp  <- t(geo_corrected)   # Samples x genes
lasso_tcga_exp <- t(tcga_corrected)  # Samples x genes
lasso_geo_exp  <- lasso_geo_exp[final_clinical$ID, , drop=FALSE]
lasso_tcga_exp <- lasso_tcga_exp[final_tcga_clinical$barcode, , drop=FALSE]


final_clinical$status <- ifelse(final_clinical$`Survival status` == "Dead", 1, 0)
final_clinical$time <- final_clinical$`Survival time (days)`
final_tcga_clinical$status <- ifelse(final_tcga_clinical$paper_OS.status == "Dead", 1, 0)
final_tcga_clinical$time <- final_tcga_clinical$paper_OS.days


##############################################################################

expr_matrix_raw <- rbind(lasso_geo_exp, lasso_tcga_exp)
data_pca_raw <- prcomp(expr_matrix_raw, scale. = FALSE)
sample_meta$PC1_raw <- data_pca_raw$x[,1]
sample_meta$PC2_raw <- data_pca_raw$x[,2]
library(ggplot2)
# Raw PCA by batch, status, location
ggplot(sample_meta, aes(x = PC1_raw, y = PC2_raw, color = batch)) +
    geom_point(size=2, alpha=0.7) + labs(title = "PCA by Batch (Raw)") + theme_classic()
ggplot(sample_meta, aes(x = PC1_raw, y = PC2_raw, color = status)) +
    geom_point(size=2, alpha=0.7) + labs(title = "PCA by Status (Raw)") + theme_classic()
ggplot(sample_meta, aes(x = PC1_raw, y = PC2_raw, color = location)) +
    geom_point(size=2, alpha=0.7) + labs(title = "PCA by Location (Raw)") + theme_classic()

##############################################################################

set.seed(123)

library(glmnet)
library(survival)

X_geo <- t(as.matrix(lasso_geo_exp))
y_geo <- final_clinical$time
event_geo <- final_clinical$status
X_geo <- X_geo[final_clinical$ID, , drop=FALSE]
X_tcga <- t(as.matrix(lasso_tcga_exp))
y_tcga <- final_tcga_clinical$time
event_tcga <- final_tcga_clinical$status
X_tcga <- X_tcga[final_tcga_clinical$barcode, , drop=FALSE]

B <- 100  # Bootstraps
cv_fit <- cv.glmnet(X_geo, Surv(y_geo, event_geo), family = "cox", alpha = 0.5)  # Elastic Net
lambdas <- cv_fit$lambda[1:50]

lasso_results <- data.frame(
  lambda = lambdas,
  geo_cindex = NA,
  geo_mean_cindex = NA,
  geo_sd_cindex = NA,
  tcga_cindex = NA,
  permutation_pval = NA,
  n_genes = NA,
  genes = I(vector("list", length(lambdas))),
  coefficients = I(vector("list", length(lambdas)))
)

for (i in seq_along(lambdas)) {
  lambda_i <- lambdas[i]
  fit <- glmnet(X_geo, Surv(y_geo, event_geo), family = "cox", alpha = 0.5, lambda = lambda_i)
  risk_scores_geo <- predict(fit, X_geo, type = "link")
  lasso_results$geo_cindex[i] <- survConcordance(Surv(y_geo, event_geo) ~ risk_scores_geo)$concordance
 
  coef_vec <- coef(fit)[,1]
  nonzero_idx <- which(coef_vec != 0)
  gene_names <- colnames(X_geo)[nonzero_idx]
  lasso_results$n_genes[i] <- length(nonzero_idx)
  lasso_results$genes[[i]] <- gene_names
  lasso_results$coefficients[[i]] <- coef_vec[nonzero_idx]
 
  geo_cindices <- numeric(B)
  for (b in 1:B) {
    sample_idx <- sample(seq_len(nrow(X_geo)), replace = TRUE)
    fit <- glmnet(X_geo[sample_idx, ], Surv(y_geo[sample_idx], event_geo[sample_idx]), family = "cox", alpha = 0.5, lambda = lambda_i)
    risk_scores <- predict(fit, X_geo, type = "link")
    geo_cindices[b] <- survConcordance(Surv(y_geo, event_geo) ~ risk_scores)$concordance
  }
  lasso_results$geo_mean_cindex[i] <- mean(geo_cindices)
  lasso_results$geo_sd_cindex[i] <- sd(geo_cindices)
 
  risk_scores_tcga <- predict(fit, X_tcga, type = "link")
  lasso_results$tcga_cindex[i] <- survConcordance(Surv(y_tcga, event_tcga) ~ risk_scores_tcga)$concordance
 
  permutation_cindices <- numeric(B)
  for (p in 1:B) {
    perm_event_tcga <- sample(event_tcga)
    permutation_cindices[p] <- survConcordance(Surv(y_tcga, perm_event_tcga) ~ risk_scores_tcga)$concordance
  }
  lasso_results$permutation_pval[i] <- mean(lasso_results$tcga_cindex[i] <= permutation_cindices)
}


lasso_genes <-lasso_results$genes[12]
lasso_coefs <- lasso_results$coefficients[12]
lasso_genes <-lasso_genes[[1]]
lasso_coefs <-lasso_coefs[[1]]

final_gene_mat_geo <- X_geo[, lasso_genes, drop=FALSE]
risk_score_geo <- as.vector(as.matrix(final_gene_mat_geo) %*% lasso_coefs)
location_geo <- as.factor(final_clinical$source_name_ch1)

# TCGA
final_gene_mat_tcga <- X_tcga[, lasso_genes, drop=FALSE]
risk_score_tcga <- as.vector(as.matrix(final_gene_mat_tcga) %*% lasso_coefs)
location_tcga <- as.factor(final_tcga_clinical$site)

#################################################################################

final_tcga_clinical$site <- NA

final_tcga_clinical$site[startsWith(tolower(final_tcga_clinical$paper_Tumor.Site), "lower abdominal")] <- "Internal trunk"
final_tcga_clinical$site[startsWith(tolower(final_tcga_clinical$paper_Tumor.Site), "retroperitoneum")] <- "Internal trunk"
final_tcga_clinical$site[startsWith(tolower(final_tcga_clinical$paper_Tumor.Site), "superficial trunk")] <- "Trunk wall"
final_tcga_clinical$site[startsWith(tolower(final_tcga_clinical$paper_Tumor.Site), "head and neck")] <- "other"
final_tcga_clinical$site[startsWith(tolower(final_tcga_clinical$paper_Tumor.Site), "chest")] <- "Internal trunk"
final_tcga_clinical$site[startsWith(trimws(tolower(final_tcga_clinical$paper_Tumor.Site)), "upper extremity")] <- "Extremities"
final_tcga_clinical$site[startsWith(trimws(tolower(final_tcga_clinical$paper_Tumor.Site)), "lower extremity")] <- "Extremities"

##########################################################################

library(data.table)
library(dplyr)
library(sva)
library(BatchQC)
library(pheatmap)
library(PCAtools)
library(limma)

gtex_aorta     <- fread("gene_tpm_v10_artery_aorta.gct.gz", skip=2)
gtex_coronary  <- fread("gene_tpm_v10_artery_coronary.gct.gz", skip=2)
gtex_tibial    <- fread("gene_tpm_v10_artery_tibial.gct.gz", skip=2)
gtex_bladder   <- fread("gene_tpm_v10_bladder.gct.gz", skip=2)
gtex_sigmoid   <- fread("gene_tpm_v10_colon_sigmoid.gct.gz", skip=2)
gtex_transverse<- fread("gene_tpm_v10_colon_transverse.gct.gz", skip=2)
gtex_muscularis<- fread("gene_tpm_v10_esophagus_muscularis.gct.gz", skip=2)
gtex_stomach   <- fread("gene_tpm_v10_stomach.gct.gz", skip=2)
gtex_ileum     <- fread("gene_tpm_v10_small_intestine_terminal_ileum.gct.gz", skip=2)

filter_tpm_matrix_gtex <- function(tpm_df, threshold=1, prop=0.2) {
  sample_cols <- colnames(tpm_df)[!colnames(tpm_df) %in% c("Name", "Description")]
  gene_filt <- rowSums(as.matrix(tpm_df[, ..sample_cols]) > threshold) > (prop * length(sample_cols))
  return(tpm_df[gene_filt, ])
}
filter_tpm_matrix_tumor <- function(tpm_df, threshold=1, prop=0.2) {
  sample_cols <- colnames(tpm_df) # all columns are samples
  gene_filt <- rowSums(as.matrix(tpm_df[, sample_cols, drop=FALSE]) > threshold) > (prop * length(sample_cols))
  return(tpm_df[gene_filt, , drop=FALSE])
}
tcga_filt <- filter_tpm_matrix_tumor(expr_tcga_correct_ID)
  <- filter_tpm_matrix_tumor(expr_geo_correct_ID)

log2_transform_datatable <- function(dt) {
  sample_cols <- setdiff(colnames(dt), c("Name", "Description"))
  dt_copy <- copy(dt) # do not modify by reference
  dt_copy[, (sample_cols) := lapply(.SD, function(x) log2(x + 1)), .SDcols = sample_cols]
  return(dt_copy)
}

gtex_aorta_filt      <- log2_transform_datatable(gtex_aorta_filt)
gtex_coronary_filt   <- log2_transform_datatable(gtex_coronary_filt)
gtex_tibial_filt     <- log2_transform_datatable(gtex_tibial_filt)
gtex_bladder_filt    <- log2_transform_datatable(gtex_bladder_filt)
gtex_sigmoid_filt    <- log2_transform_datatable(gtex_sigmoid_filt)
gtex_transverse_filt <- log2_transform_datatable(gtex_transverse_filt)
gtex_muscularis_filt <- log2_transform_datatable(gtex_muscularis_filt)
gtex_stomach_filt    <- log2_transform_datatable(gtex_stomach_filt)
gtex_ileum_filt      <- log2_transform_datatable(gtex_ileum_filt)
common_genes <- Reduce(intersect, list(
  rownames(tcga_filt),
  rownames(geo_filt),
  gtex_aorta_filt$Description,
  gtex_coronary_filt$Description,
  gtex_tibial_filt$Description,
  gtex_bladder_filt$Description,
  gtex_sigmoid_filt$Description,
  gtex_transverse_filt$Description,
  gtex_muscularis_filt$Description,
  gtex_stomach_filt$Description,
  gtex_ileum_filt$Description
))
get_sample_cols <- function(df) setdiff(colnames(df), c("Name", "Description"))
sample_cols_aorta      <- get_sample_cols(gtex_aorta_filt)
sample_cols_coronary   <- get_sample_cols(gtex_coronary_filt)
sample_cols_tibial     <- get_sample_cols(gtex_tibial_filt)
sample_cols_bladder    <- get_sample_cols(gtex_bladder_filt)
sample_cols_sigmoid    <- get_sample_cols(gtex_sigmoid_filt)
sample_cols_transverse <- get_sample_cols(gtex_transverse_filt)
sample_cols_muscularis <- get_sample_cols(gtex_muscularis_filt)
sample_cols_stomach    <- get_sample_cols(gtex_stomach_filt)
sample_cols_ileum      <- get_sample_cols(gtex_ileum_filt)

expr_aorta_common      <- gtex_aorta_filt[match(common_genes, gtex_aorta_filt$Description), ..sample_cols_aorta]
expr_coronary_common   <- gtex_coronary_filt[match(common_genes, gtex_coronary_filt$Description), ..sample_cols_coronary]
expr_tibial_common     <- gtex_tibial_filt[match(common_genes, gtex_tibial_filt$Description), ..sample_cols_tibial]
expr_bladder_common    <- gtex_bladder_filt[match(common_genes, gtex_bladder_filt$Description), ..sample_cols_bladder]
expr_sigmoid_common    <- gtex_sigmoid_filt[match(common_genes, gtex_sigmoid_filt$Description), ..sample_cols_sigmoid]
expr_transverse_common <- gtex_transverse_filt[match(common_genes, gtex_transverse_filt$Description), ..sample_cols_transverse]
expr_muscularis_common <- gtex_muscularis_filt[match(common_genes, gtex_muscularis_filt$Description), ..sample_cols_muscularis]
expr_stomach_common    <- gtex_stomach_filt[match(common_genes, gtex_stomach_filt$Description), ..sample_cols_stomach]
expr_ileum_common      <- gtex_ileum_filt[match(common_genes, gtex_ileum_filt$Description), ..sample_cols_ileum]

tcga_common <- tcga_filt[common_genes, , drop=FALSE]
geo_common  <- geo_filt[common_genes, , drop=FALSE]

tcga_common_log <- log2(tcga_common + 1)
geo_common_log  <- log2(geo_common + 1)

tumor_mat <- cbind(tcga_common_log, geo_common_log)
rownames(tumor_mat) <- common_genes
tumor_batch <- c(rep("TCGA", ncol(tcga_common_log)), rep("GEO", ncol(geo_common_log)))
tumor_mat_combat <- ComBat(as.matrix(tumor_mat), batch = tumor_batch)

normal_mat <- cbind(
  expr_aorta_common,
  expr_coronary_common,
  expr_tibial_common,
  expr_bladder_common,
  expr_sigmoid_common,
  expr_transverse_common,
  expr_muscularis_common,
  expr_stomach_common,
  expr_ileum_common
)
normal_mat <- as.matrix(normal_mat)
rownames(normal_mat) <- common_genes
normal_batch <- c(
  rep("Aorta", ncol(expr_aorta_common)),
  rep("Coronary", ncol(expr_coronary_common)),
  rep("Tibial", ncol(expr_tibial_common)),
  rep("Bladder", ncol(expr_bladder_common)),
  rep("Sigmoid", ncol(expr_sigmoid_common)),
  rep("Transverse", ncol(expr_transverse_common)),
  rep("Muscularis", ncol(expr_muscularis_common)),
  rep("Stomach", ncol(expr_stomach_common)),
  rep("Ileum", ncol(expr_ileum_common))
)

normal_mat_combat <- ComBat(as.matrix(normal_mat), batch = normal_batch)


set.seed(2025)
desired_extremity <- 40
desired_trunkwall <- 16
desired_internal  <- 19
region_dist <- c(Extremity = desired_extremity, Trunk_wall = desired_trunkwall, Internal_trunk = desired_internal)

tissue_to_region <- c(
  "Aorta" = "Internal_trunk",
  "Coronary" = "Internal_trunk",
  "Tibial" = "Extremity",
  "Bladder" = "Trunk_wall",
  "Sigmoid" = "Internal_trunk",
  "Transverse" = "Internal_trunk",
  "Muscularis" = "Trunk_wall",
  "Stomach" = "Internal_trunk",
  "Ileum" = "Internal_trunk"
)
normal_region <- tissue_to_region[normal_batch]
normal_idx <- unlist(lapply(names(region_dist), function(region) {
  region_idx <- which(normal_region == region)
  if(length(region_idx) < region_dist[region]) {
    warning(sprintf("Only %d samples available for %s, asked for %d.", length(region_idx), region, region_dist[region]))
    sample(region_idx, length(region_idx)) # sample all available
  } else {
    sample(region_idx, region_dist[region])
  }
}))

normal_mat_stratified <- normal_mat_combat[, normal_idx]
normal_region_stratified <- normal_region[normal_idx]
normal_batch_stratified  <- normal_batch[normal_idx]

keep_idx <- final_tcga_clinical$site != "other"
final_tcga_clinical <- final_tcga_clinical[keep_idx, ]

#####################################################################################

top_var_genes <- function(mat, n = 2000) {
  vars <- apply(mat, 1, var)
  o <- order(vars, decreasing = TRUE)
  mat[o[1:n], , drop=FALSE]
}

N_HVG <- 2000

tumor_mat_combat_hvg  <- top_var_genes(tumor_mat_combat, N_HVG)
normal_mat_combat_hvg <- top_var_genes(normal_mat_combat, N_HVG)

# Harmonize HVGs for combined PCA (intersection for apples-to-apples, or union if analyzing separately)
hvg_genes <- intersect(rownames(tumor_mat_combat_hvg), rownames(normal_mat_combat_hvg))
tumor_mat_combat_hvg  <- tumor_mat_combat_hvg[hvg_genes, , drop=FALSE]
normal_mat_combat_hvg <- normal_mat_combat_hvg[hvg_genes, , drop=FALSE]

mat_combined <- cbind(tumor_mat_combat_hvg, normal_mat_combat_hvg)
condition_vector <- c(rep("Tumor", ncol(tumor_mat_combat_hvg)), rep("Normal", ncol(normal_mat_combat_hvg)))
metadata <- data.frame(Condition = condition_vector)
rownames(metadata) <- colnames(mat_combined)

# PCA (with HVGs)
pca_all <- pca(mat_combined, metadata = metadata)

# --- Density QC plots unchanged ---
plotDensities(tumor_mat_combat[, 1:20], legend = FALSE, main = "Tumor - Batch Corrected")
plotDensities(normal_mat_combat[, 1:20], legend = FALSE, main = "Normal - Batch Corrected")

#####################################################################################

gene_panel_filtered <- intersect(gene_panel, common_genes)

tumor_mat_panel   <- tumor_mat_combat[gene_panel_filtered, , drop=FALSE]
normal_mat_panel  <- normal_mat_stratified[gene_panel_filtered, , drop=FALSE]

tumor_indices <- split(seq_along(tumor_batch), tumor_batch)
lasso_tcga_exp <- tumor_mat_panel[, tumor_indices[["TCGA"]], drop=FALSE]
lasso_geo_exp  <- tumor_mat_panel[, tumor_indices[["GEO"]],  drop=FALSE]

TCGA_mean   <- apply(lasso_tcga_exp , 1, mean, na.rm=TRUE)
TCGA_median <- apply(lasso_tcga_exp , 1, median, na.rm=TRUE)
GEO_mean    <- apply(lasso_geo_exp  ,  1, mean, na.rm=TRUE)
GEO_median  <- apply(lasso_geo_exp  ,  1, median, na.rm=TRUE)
NORMAL_mean   <- apply(normal_mat_panel, 1, mean, na.rm=TRUE)
NORMAL_median <- apply(normal_mat_panel, 1, median, na.rm=TRUE)

log2FC_TCGA_vs_Normal_mean   <- TCGA_mean   - NORMAL_mean
log2FC_TCGA_vs_Normal_median <- TCGA_median - NORMAL_median
log2FC_GEO_vs_Normal_mean    <- GEO_mean    - NORMAL_mean
log2FC_GEO_vs_Normal_median  <- GEO_median  - NORMAL_median

FC_results_table <- data.frame(
    Gene                       = gene_panel_filtered,
    TCGA_Mean                  = TCGA_mean,
    TCGA_Median                = TCGA_median,
    GEO_Mean                   = GEO_mean,
    GEO_Median                 = GEO_median,
    Normal_Mean                = NORMAL_mean,
    Normal_Median              = NORMAL_median,
    log2FC_TCGA_vs_Normal_Mean = log2FC_TCGA_vs_Normal_mean,
    log2FC_TCGA_vs_Normal_Median = log2FC_TCGA_vs_Normal_median,
    log2FC_GEO_vs_Normal_Mean  = log2FC_GEO_vs_Normal_mean,
    log2FC_GEO_vs_Normal_Median = log2FC_GEO_vs_Normal_median
)

write.csv(FC_results_table, "foldchange_TCGA_GEO_vs_Normal_gene_panel.csv", row.names=FALSE)

################################################################################################

library(survival)
library(survminer)
library(forestmodel)


high_risk_geo <- risk_score_geo > median(risk_score_geo)
plotdata_geo <- data.frame(time = final_clinical$time, 
                           status = final_clinical$status, 
                           high_risk_geo = high_risk_geo,
                           location_geo = location_geo)

fit_geo <- survfit(Surv(time, status) ~ high_risk_geo, data = plotdata_geo)
ggsurvplot(fit_geo, data = plotdata_geo, pval = TRUE, risk.table = TRUE)
fit_geo_loc <- survfit(Surv(time, status) ~ location_geo, data = plotdata_geo)
ggsurvplot(fit_geo_loc, data = plotdata_geo, pval = TRUE, risk.table = TRUE)


high_risk_tcga <- risk_score_tcga > median(risk_score_tcga)
plotdata_tcga <- data.frame(
  time = final_tcga_clinical$time,
  status = final_tcga_clinical$status,
  high_risk_tcga = high_risk_tcga,
  location_tcga = location_tcga
)
fit_tcga <- survfit(Surv(time, status) ~ high_risk_tcga, data = plotdata_tcga)
ggsurvplot(fit_tcga, data = plotdata_tcga, pval = TRUE, risk.table = TRUE, 
           title = "TCGA Kaplan-Meier: High vs Low LASSO Risk Score",
           legend.labs = c("Low", "High"))
fit_tcga_loc <- survfit(Surv(time, status) ~ location_tcga, data = plotdata_tcga)
ggsurvplot(fit_tcga_loc, data = plotdata_tcga, pval = TRUE, risk.table = TRUE,
           title = "TCGA Kaplan-Meier: By Location")



###Linear model


geo_mvr_cox <- coxph(Surv(time, status) ~ risk_score_geo + location_geo, data=plotdata_geo)
summary(geo_mvr_cox)
tcga_mvr_cox <- coxph(Surv(time, status) ~ risk_score_tcga + location_tcga, data=plotdata_tcga)
summary(tcga_mvr_cox)

geo_lp <- predict(geo_mvr_cox, type="lp")
plotdata_geo$geo_lp <- geo_lp

# Stratify by median predicted risk (final Cox model)
geo_group <- geo_lp > median(geo_lp)
plotdata_geo$geo_group <- geo_group

# KM analysis
fit_geo_final <- survfit(Surv(time, status) ~ geo_group, data = plotdata_geo)
ggsurvplot(fit_geo_final, data = plotdata_geo, pval = TRUE, risk.table = TRUE,
           title = "KM by Linear Predictor (risk score + location): GEO",
           legend.labs = c("Low Risk", "High Risk"))

tcga_lp <- predict(tcga_mvr_cox, newdata = plotdata_tcga, type="lp")
plotdata_tcga$tcga_lp <- tcga_lp

# Median stratification
tcga_group <- tcga_lp > median(tcga_lp)
plotdata_tcga$tcga_group <- tcga_group

# KM analysis
fit_tcga_final <- survfit(Surv(time, status) ~ tcga_group, data = plotdata_tcga)
ggsurvplot(fit_tcga_final, data = plotdata_tcga, pval = TRUE, risk.table = TRUE,
           title = "KM by Linear Predictor (risk score + location): TCGA",
           legend.labs = c("Low Risk", "High Risk"))

# PCA (genes should already be z-scored per pipeline)
data_pca <- prcomp(expr_matrix, scale. = FALSE)

pca_df <- data.frame(
    PC1 = data_pca$x[, 1],
    PC2 = data_pca$x[, 2],
    batch = batch_labels
)

ggplot(pca_df, aes(x = PC1, y = PC2, color = batch)) +
    geom_point(size=2, alpha=0.7) +
    labs(title = "PCA: LASSO gene expression profiles") +
    theme_classic()

library(Rtsne)
set.seed(42)
tsne_out <- Rtsne(expr_matrix, dims = 2, perplexity = 30)
tsne_df <- data.frame(
    tSNE1 = tsne_out$Y[, 1],
    tSNE2 = tsne_out$Y[, 2],
    batch = batch_labels
)

ggplot(tsne_df, aes(x = tSNE1, y = tSNE2, color = batch)) +
    geom_point(size=2, alpha=0.7) +
    labs(title = "t-SNE: LASSO gene expression profiles") +
    theme_classic()


######################################################################

final_clinical$metastasis_binary <- ifelse(final_clinical$`metastasis:ch1` == "yes", 1, 0)
final_clinical$recurrence_time <- sample_info$`time:ch1`[match(final_clinical$ID, sample_info$GSM_ID)]
final_clinical$recurrence_time  <- as.numeric(final_clinical$recurrence_time)  * 365.25

geo_response <- final_clinical$metastasis_binary
geo_response_time <- final_clinical$recurrence_time


distant_rec_vec <- clin@listData[["paper_distant recurrence"]]
names(distant_rec_vec) <- clin@listData[["barcode"]]
final_tcga_clinical$distant_recurrence <- distant_rec_vec[final_tcga_clinical$barcode]
final_tcga_clinical$metastasis_binary <- ifelse(final_tcga_clinical$distant_recurrence == "Distant Metastasis", 1, 0)
tcga_response <- final_tcga_clinical$metastasis_binary

distant_time_vec <- clin@listData[["paper_RFS days"]]
names(distant_time_vec) <- clin@listData[["barcode"]]
final_tcga_clinical$recurrence_time <- distant_time_vec[final_tcga_clinical$barcode]
tcga_response_time<- final_tcga_clinical$recurrence_time



X_geo <- lasso_geo_exp
y_geo <- final_clinical$metastasis_binary
X_geo <- X_geo[final_clinical$ID, , drop=FALSE]

X_tcga <- lasso_tcga_exp
y_tcga <- final_tcga_clinical$metastasis_binary
X_tcga <- X_tcga[final_tcga_clinical$barcode, , drop=FALSE]

# CRITICAL: Scale the data
X_geo_scaled <- scale(X_geo)
X_tcga_scaled <- scale(X_tcga, center = attr(X_geo_scaled, "scaled:center"), 
                       scale = attr(X_geo_scaled, "scaled:scale"))

B <- 100  # Bootstrap iterations

# Cross-validation for lambda selection
cv_fit <- cv.glmnet(X_geo_scaled, y_geo, family = "binomial", alpha = 1)
lambdas <- cv_fit$lambda[1:100]  # Use first 100 lambdas

# Initialize ENHANCED results data frame with GEO sensitivity and specificity
metastasis_results <- data.frame(
    lambda = lambdas,
    geo_auc = NA,
    geo_mean_auc = NA,
    geo_sd_auc = NA,
    geo_accuracy = NA,
    geo_sensitivity = NA,        # NEW: GEO sensitivity
    geo_specificity = NA,        # NEW: GEO specificity
    tcga_auc = NA,
    tcga_accuracy = NA,
    tcga_sensitivity = NA,
    tcga_specificity = NA,
    permutation_pval = NA,
    n_genes = NA,
    genes = I(vector("list", length(lambdas))),
    coefficients = I(vector("list", length(lambdas)))
)

# Main LASSO loop with GEO sensitivity/specificity calculation
cat("Starting LASSO metastasis prediction with comprehensive metrics...\n")

for (i in seq_along(lambdas)) {
    lambda_i <- lambdas[i]
    
    # Fit LASSO model on SCALED data
    fit <- glmnet(X_geo_scaled, y_geo, family = "binomial", alpha = 1, lambda = lambda_i)

    pred_prob_geo <- predict(fit, X_geo_scaled, type = "response")
    pred_class_geo <- ifelse(pred_prob_geo > 0.5, 1, 0)
    
    # Calculate training AUC
    roc_geo <- roc(y_geo, as.numeric(pred_prob_geo), quiet = TRUE)
    metastasis_results$geo_auc[i] <- auc(roc_geo)
    
    # Calculate confusion matrix for GEO (training set)
    conf_mat_geo <- confusionMatrix(
        factor(pred_class_geo, levels = c(0, 1)),
        factor(y_geo, levels = c(0, 1)),
        positive = "1"
    )
    
    # Extract GEO metrics from confusion matrix
    metastasis_results$geo_accuracy[i] <- conf_mat_geo$overall['Accuracy']
    metastasis_results$geo_sensitivity[i] <- conf_mat_geo$byClass['Sensitivity']
    metastasis_results$geo_specificity[i] <- conf_mat_geo$byClass['Specificity']
    
    # Handle NA values (can occur when all predictions are same class)
    if(is.na(metastasis_results$geo_sensitivity[i])) {
        metastasis_results$geo_sensitivity[i] <- 0
    }
    if(is.na(metastasis_results$geo_specificity[i])) {
        metastasis_results$geo_specificity[i] <- 0
    }
    
    # Extract coefficients
    coef_matrix <- coef(fit)
    nonzero_coefs <- coef_matrix[coef_matrix[,1] != 0, , drop = FALSE]
    gene_coefs <- nonzero_coefs[-1, , drop = FALSE]  # Remove intercept
    
    metastasis_results$n_genes[i] <- nrow(gene_coefs)
    metastasis_results$genes[[i]] <- rownames(gene_coefs)
    metastasis_results$coefficients[[i]] <- as.numeric(gene_coefs[,1])

    geo_aucs <- numeric(B)
    for (b in 1:B) {
        sample_idx <- sample(seq_len(nrow(X_geo_scaled)), replace = TRUE)
        fit_boot <- glmnet(X_geo_scaled[sample_idx, ], y_geo[sample_idx], 
                           family = "binomial", alpha = 1, lambda = lambda_i)
        pred_prob_boot <- predict(fit_boot, X_geo_scaled, type = "response")
        
        tryCatch({
            roc_boot <- roc(y_geo, as.numeric(pred_prob_boot), quiet = TRUE)
            geo_aucs[b] <- auc(roc_boot)
        }, error = function(e) {
            geo_aucs[b] <- 0.5
        })
    }
    
    metastasis_results$geo_mean_auc[i] <- mean(geo_aucs)
    metastasis_results$geo_sd_auc[i] <- sd(geo_aucs)

    pred_prob_tcga <- predict(fit, X_tcga_scaled, type = "response")
    pred_class_tcga <- ifelse(pred_prob_tcga > 0.5, 1, 0)
    
    # Calculate TCGA validation metrics
    roc_tcga <- roc(y_tcga, as.numeric(pred_prob_tcga), quiet = TRUE)
    metastasis_results$tcga_auc[i] <- auc(roc_tcga)
    
    # Confusion matrix for TCGA validation
    conf_mat_tcga <- confusionMatrix(
        factor(pred_class_tcga, levels = c(0, 1)),
        factor(y_tcga, levels = c(0, 1)),
        positive = "1"
    )
    
    metastasis_results$tcga_accuracy[i] <- conf_mat_tcga$overall['Accuracy']
    metastasis_results$tcga_sensitivity[i] <- conf_mat_tcga$byClass['Sensitivity']
    metastasis_results$tcga_specificity[i] <- conf_mat_tcga$byClass['Specificity']
    
    # Handle NA values for TCGA
    if(is.na(metastasis_results$tcga_sensitivity[i])) {
        metastasis_results$tcga_sensitivity[i] <- 0
    }
    if(is.na(metastasis_results$tcga_specificity[i])) {
        metastasis_results$tcga_specificity[i] <- 0
    }

    permutation_aucs <- numeric(B)
    for (p in 1:B) {
        perm_y_tcga <- sample(y_tcga)
        tryCatch({
            roc_perm <- roc(perm_y_tcga, as.numeric(pred_prob_tcga), quiet = TRUE)
            permutation_aucs[p] <- auc(roc_perm)
        }, error = function(e) {
            permutation_aucs[p] <- 0.5
        })
    }
    
    metastasis_results$permutation_pval[i] <- mean(metastasis_results$tcga_auc[i] <= permutation_aucs)
    
    # Progress indicator
    if (i %% 10 == 0) {
        cat(sprintf("Completed lambda %d of %d (%.1f%%)\n", 
                    i, length(lambdas), (i/length(lambdas))*100))
    }
}

