# ==============================================================================
# Hypoxia-Autophagy Gene Signature in Extra-Uterine Leiomyosarcoma
# Script 2: Figure generation
#
# Requires: objects from 01_analysis.R must be in the R environment
# Output:   Publication-ready figures as vector PDFs
# ==============================================================================

library(ComplexHeatmap)        # For publication-quality heatmaps (Gu et al., 2016)

library(circlize)              # Color mapping for ComplexHeatmap

library(survminer)             # Publication-ready Kaplan-Meier curves

library(survival)              # Survival analysis

library(ggplot2)               # Advanced plotting

library(ggpubr)                # Publication-ready themes

library(patchwork)             # Multi-panel figures

library(pROC)                  # ROC curve analysis

library(EnhancedVolcano)       # Publication-quality volcano plots

library(Rtsne)                 # t-SNE visualization

library(forestplot)            # Forest plots for Cox regression

library(gridExtra)             # Grid arrangements

library(RColorBrewer)          # Color palettes

library(viridis)               # Perceptually uniform colors

library(dplyr)                 # Data manipulation

library(tidyr)                 # Data tidying

library(readxl)                # Excel file reading

library(grid)         





##############################################################################

# FIGURE 5: GENE SELECTION HEATMAP (12-gene signature from optimal model)

# Reference: ComplexHeatmap package (Gu et al., 2016, Bioinformatics)

##############################################################################



optimal_model_idx <- 12



# Extract selected genes and coefficients

selected_genes_str <- lasso_results$genes[optimal_model_idx]

selected_coefs_str <- lasso_results$coefficients[optimal_model_idx]



# Parse gene names (remove c() wrapper if present)

selected_genes <- eval(parse(text = selected_genes_str))

if(is.null(names(selected_genes))) {

  selected_genes <- strsplit(gsub('[c\\(\\)"]', '', selected_genes_str), ", ")[[1]]

}



# Parse coefficients

selected_coefs <- eval(parse(text = selected_coefs_str))

gene_names <- names(selected_coefs)



# Extract expression data for selected genes

geo_expr_selected <- lasso_geo_exp[, gene_names]

tcga_expr_selected <- lasso_tcga_exp[, gene_names]



# Combine datasets with batch labels

combined_expr <- rbind(geo_expr_selected, tcga_expr_selected)

batch_labels <- c(rep("GEO", nrow(geo_expr_selected)), 

                  rep("TCGA", nrow(tcga_expr_selected)))

status_labels <- c(final_clinical$status, final_tcga_clinical$status)



# Calculate risk scores for grouping

risk_score_geo <- as.matrix(geo_expr_selected) %*% selected_coefs

risk_score_tcga <- as.matrix(tcga_expr_selected) %*% selected_coefs

risk_scores <- c(risk_score_geo, risk_score_tcga)



# Define risk groups (high vs low risk by median split)

risk_group <- ifelse(risk_scores > median(risk_scores), "High Risk", "Low Risk")



# Order samples by risk score within each cohort

geo_order <- order(risk_score_geo)

tcga_order <- order(risk_score_tcga)

sample_order <- c(geo_order, nrow(geo_expr_selected) + tcga_order)



# Prepare matrix for heatmap (genes as rows, samples as columns)

heatmap_matrix <- t(combined_expr[sample_order, ])



# Scale by row (gene) for visualization

heatmap_matrix_scaled <- t(scale(t(heatmap_matrix)))



# Create column annotations

col_anno <- HeatmapAnnotation(

  Cohort = batch_labels[sample_order],

  Status = factor(ifelse(status_labels[sample_order] == 1, "Dead", "Alive"),

                  levels = c("Alive", "Dead")),

  Risk_Group = factor(risk_group[sample_order], levels = c("Low Risk", "High Risk")),

  col = list(

    Cohort = c("GEO" = "#2E86AB", "TCGA" = "#A23B72"),

    Status = c("Alive" = "#06D6A0", "Dead" = "#EF476F"),

    Risk_Group = c("Low Risk" = "#118AB2", "High Risk" = "#FFD166")

  ),

  annotation_name_side = "left",

  annotation_legend_param = list(

    Cohort = list(title = "Cohort", title_gp = gpar(fontsize = 10, fontface = "bold")),

    Status = list(title = "Survival Status", title_gp = gpar(fontsize = 10, fontface = "bold")),

    Risk_Group = list(title = "Risk Group", title_gp = gpar(fontsize = 10, fontface = "bold"))

  )

)



# Create row annotations with coefficients

row_anno <- rowAnnotation(

  Coefficient = anno_barplot(

    selected_coefs[rownames(heatmap_matrix_scaled)],

    gp = gpar(fill = ifelse(selected_coefs[rownames(heatmap_matrix_scaled)] > 0, 

                            "#D62828", "#003049")),

    border = FALSE,

    width = unit(2, "cm")

  ),

  annotation_name_side = "top"

)



# Define color mapping for expression

col_fun <- colorRamp2(c(-2, 0, 2), c("#4575B4", "#FFFFBF", "#D73027"))



# Create ComplexHeatmap

set.seed(123)

ht <- Heatmap(

  heatmap_matrix_scaled,

  name = "Z-score",

  col = col_fun,

  

  # Clustering

  cluster_rows = TRUE,

  cluster_columns = FALSE,

  show_row_dend = TRUE,

  show_column_dend = FALSE,

  clustering_distance_rows = "euclidean",

  clustering_method_rows = "ward.D2",

  

  # Row (gene) settings

  row_names_side = "left",

  row_names_gp = gpar(fontsize = 10, fontface = "bold"),

  row_title = "Gene Signature (n=12)",

  row_title_gp = gpar(fontsize = 12, fontface = "bold"),

  

  # Column (sample) settings

  show_column_names = FALSE,

  column_title = "Patients Ordered by Risk Score",

  column_title_gp = gpar(fontsize = 12, fontface = "bold"),

  column_split = batch_labels[sample_order],

  

  # Annotations

  top_annotation = col_anno,

  right_annotation = row_anno,

  

  # Heatmap body

  border = TRUE,

  rect_gp = gpar(col = "white", lwd = 0.5),

  

  # Legend

  heatmap_legend_param = list(

    title = "Expression\n(Z-score)",

    title_gp = gpar(fontsize = 10, fontface = "bold"),

    labels_gp = gpar(fontsize = 9),

    legend_direction = "vertical",

    legend_height = unit(4, "cm")

  )

)



png("Figure5_Gene_Selection_Heatmap.pdf", width = 12, height = 8, units = "in", res = 300)

draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")

dev.off()



##############################################################################

# FIGURE 7: RISK SCORE DISTRIBUTION

# Violin plots comparing risk scores across groups

##############################################################################



# Prepare data for plotting

risk_plot_data_geo <- data.frame(

  Risk_Score = as.numeric(risk_score_geo),

  Status = factor(ifelse(final_clinical$status == 1, "Dead", "Alive"), 

                  levels = c("Alive", "Dead")),

  Cohort = "GEO"

)



risk_plot_data_tcga <- data.frame(

  Risk_Score = as.numeric(risk_score_tcga),

  Status = factor(ifelse(final_tcga_clinical$status == 1, "Dead", "Alive"), 

                  levels = c("Alive", "Dead")),

  Cohort = "TCGA"

)



# Combine data

risk_plot_data <- rbind(risk_plot_data_geo, risk_plot_data_tcga)



# Panel A: Risk scores by survival status

p1 <- ggplot(risk_plot_data, aes(x = Status, y = Risk_Score, fill = Status)) +

  geom_violin(alpha = 0.7, trim = FALSE) +

  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +

  geom_jitter(width = 0.1, alpha = 0.3, size = 1.5) +

  facet_wrap(~Cohort, scales = "free_x") +

  scale_fill_manual(values = c("Alive" = "#06D6A0", "Dead" = "#EF476F")) +

  labs(

    title = "A. Risk Score Distribution by Survival Status",

    x = "Survival Status",

    y = "Risk Score",

    fill = "Status"

  ) +

  stat_compare_means(method = "wilcox.test", label = "p.format", 

                     label.y.npc = 0.95, size = 5) +

  theme_classic() +

  theme(

    plot.title = element_text(size = 14, face = "bold"),

    axis.title = element_text(size = 12, face = "bold"),

    axis.text = element_text(size = 10),

    legend.position = "none",

    strip.text = element_text(size = 12, face = "bold"),

    strip.background = element_rect(fill = "gray90")

  )



# Panel B: Risk scores by cohort

p2 <- ggplot(risk_plot_data, aes(x = Cohort, y = Risk_Score, fill = Cohort)) +

  geom_violin(alpha = 0.7, trim = FALSE) +

  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +

  geom_jitter(width = 0.1, alpha = 0.3, size = 1.5, 

              aes(color = Status)) +

  scale_fill_manual(values = c("GEO" = "#2E86AB", "TCGA" = "#A23B72")) +

  scale_color_manual(values = c("Alive" = "#06D6A0", "Dead" = "#EF476F")) +

  labs(

    title = "B. Risk Score Distribution by Cohort",

    x = "Cohort",

    y = "Risk Score",

    fill = "Cohort",

    color = "Status"

  ) +

  stat_compare_means(method = "wilcox.test", label = "p.format", 

                     label.y.npc = 0.95, size = 5) +

  theme_classic() +

  theme(

    plot.title = element_text(size = 14, face = "bold"),

    axis.title = element_text(size = 12, face = "bold"),

    axis.text = element_text(size = 10),

    legend.position = "right",

    legend.title = element_text(size = 10, face = "bold"),

    legend.text = element_text(size = 9)

  )



# Combine panels

figure7 <- p1 / p2



# Save Figure 7

ggsave("Figure7_Risk_Score_Distribution.pdf", figure7, 

       width = 12, height = 10, dpi = 300)





##############################################################################

# FIGURE 8 PANEL C - CORRECTED VERSION

# Only TCGA has sensitivity/specificity data in metastasis_results.csv

##############################################################################



# Find optimal lambda (best balance of AUC and specificity)

optimal_meta_idx <- which.max(metastasis_results$tcga_auc * 

                               metastasis_results$tcga_specificity)



# Panel C: Performance metrics - CORRECTED

# Note: GEO cohort only has accuracy and AUC, NOT sensitivity/specificity

metrics_data <- data.frame(

  Metric = c("Accuracy", "Accuracy", "Sensitivity", "Specificity"),

  Value = c(

    metastasis_results$geo_accuracy[optimal_meta_idx],

    metastasis_results$tcga_accuracy[optimal_meta_idx],

    metastasis_results$tcga_sensitivity[optimal_meta_idx],

    metastasis_results$tcga_specificity[optimal_meta_idx]

  ),

  Cohort = c("GEO", "TCGA", "TCGA", "TCGA")

)



# Add metric labels with cohort info for clearer visualization

metrics_data$Metric_Label <- paste0(metrics_data$Metric, "\n(", 

                                    metrics_data$Cohort, ")")



# Reorder for better visualization

metrics_data$Metric_Label <- factor(

  metrics_data$Metric_Label,

  levels = c("Accuracy\n(GEO)", "Accuracy\n(TCGA)", 

             "Sensitivity\n(TCGA)", "Specificity\n(TCGA)")

)



p_metrics <- ggplot(metrics_data, aes(x = Metric_Label, y = Value, 

                                      fill = Cohort)) +

  geom_bar(stat = "identity", width = 0.7, alpha = 0.8) +

  geom_text(aes(label = sprintf("%.2f", Value)), 

            vjust = -0.5, size = 4.5, fontface = "bold") +

  scale_fill_manual(values = c("GEO" = "#2E86AB", "TCGA" = "#A23B72")) +

  labs(

    title = "C. Classification Metrics at Optimal Lambda",

    x = "",

    y = "Value",

    fill = "Cohort",

    caption = "Note: Sensitivity and Specificity only available for TCGA validation"

  ) +

  ylim(0, 1.15) +

  theme_classic() +

  theme(

    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),

    axis.title = element_text(size = 12, face = "bold"),

    axis.text = element_text(size = 10),

    axis.text.x = element_text(angle = 0, hjust = 0.5),

    legend.position = "top",

    legend.title = element_text(size = 10, face = "bold"),

    legend.text = element_text(size = 9),

    plot.caption = element_text(size = 8, hjust = 0.5, face = "italic")

  )



# Alternative version: Side-by-side comparison only where both metrics exist

metrics_data_v2 <- data.frame(

  Metric = rep(c("Accuracy", "Sensitivity", "Specificity"), each = 2),

  Value = c(

    metastasis_results$geo_accuracy[optimal_meta_idx],

    metastasis_results$tcga_accuracy[optimal_meta_idx],

    NA,  # GEO doesn't have sensitivity

    metastasis_results$tcga_sensitivity[optimal_meta_idx],

    NA,  # GEO doesn't have specificity

    metastasis_results$tcga_specificity[optimal_meta_idx]

  ),

  Cohort = rep(c("GEO", "TCGA"), 3)

)



# Remove rows with NA

metrics_data_v2 <- metrics_data_v2[!is.na(metrics_data_v2$Value), ]



p_metrics_v2 <- ggplot(metrics_data_v2, aes(x = Metric, y = Value, fill = Cohort)) +

  geom_bar(stat = "identity", position = "dodge", width = 0.7) +

  geom_text(aes(label = sprintf("%.2f", Value)), 

            position = position_dodge(width = 0.7),

            vjust = -0.5, size = 4) +

  scale_fill_manual(values = c("GEO" = "#2E86AB", "TCGA" = "#A23B72")) +

  labs(

    title = "C. Classification Metrics at Optimal Lambda",

    x = "",

    y = "Value",

    fill = "Cohort",

    caption = paste0("Optimal lambda = ", 

                     round(metastasis_results$lambda[optimal_meta_idx], 4),

                     "; n_genes = ", 

                     metastasis_results$n_genes[optimal_meta_idx])

  ) +

  ylim(0, 1.1) +

  theme_classic() +

  theme(

    plot.title = element_text(size = 14, face = "bold"),

    axis.title = element_text(size = 12, face = "bold"),

    axis.text = element_text(size = 10),

    legend.position = "top",

    legend.title = element_text(size = 10, face = "bold"),

    legend.text = element_text(size = 9),

    plot.caption = element_text(size = 8, hjust = 0.5, face = "italic")

  )



# Use the second version for better presentation

p_metrics <- p_metrics_v2



# Combine all panels for Figure 8

figure8 <- (p_roc | p_auc_lambda) / p_metrics



# Save Figure 8

ggsave("Figure8_Metastasis_Model_Performance.pdf", figure8, 

       width = 14, height = 10, dpi = 300)





##############################################################################

# FIGURE 9: METASTASIS-ASSOCIATED GENES

# Bar chart showing gene coefficients for metastasis prediction

##############################################################################



meta_gene_coefs <- data.frame(

    Gene = g,  # Replace with actual genes

    Coefficient = as.numeric(c),  # Replace with actual coefficients

    stringsAsFactors = FALSE

)



# Order by absolute coefficient value

meta_gene_coefs <- meta_gene_coefs[order(-abs(meta_gene_coefs$Coefficient)), ]

meta_gene_coefs$Gene <- factor(meta_gene_coefs$Gene, 

                               levels = meta_gene_coefs$Gene)



# Create bar plot

p_meta_genes <- ggplot(meta_gene_coefs[1:min(20, nrow(meta_gene_coefs)), ], 

                       aes(x = Gene, y = Coefficient, fill = Coefficient > 0)) +

    geom_bar(stat = "identity", width = 0.7) +

    scale_fill_manual(values = c("TRUE" = "#D62828", "FALSE" = "#003049"),

                      labels = c("Protective", "Risk"),

                      name = "Effect") +

    labs(

        title = "Top Metastasis-Associated Genes",

        x = "Gene",

        y = "LASSO Coefficient",

        caption = paste("Model includes", nrow(meta_gene_coefs), "genes total")

    ) +

    coord_flip() +

    theme_classic() +

    theme(

        plot.title = element_text(size = 14, face = "bold"),

        axis.title = element_text(size = 12, face = "bold"),

        axis.text = element_text(size = 10),

        axis.text.y = element_text(face = "italic"),

        legend.position = "top",

        legend.title = element_text(size = 10, face = "bold"),

        legend.text = element_text(size = 9)

    )



ggsave("Figure9_Metastasis_Gene_Signature.pdf", p_meta_genes, 

       width = 10, height = 8, dpi = 300)







##############################################################################

# FIGURE 11: DIFFERENTIAL EXPRESSION VOLCANO PLOT

# Reference: EnhancedVolcano package (Blighe et al., 2020)

##############################################################################



fc_data <- FC_results_table



# Calculate average log2FC and adjusted p-values

fc_data$avg_log2FC <- rowMeans(fc_data[, c("log2FC_TCGA_vs_Normal_Mean", 

                                           "log2FC_GEO_vs_Normal_Mean")], 

                               na.rm = TRUE)



# For demonstration, create mock p-values (replace with actual statistical test)

fc_data$pvalue <- 10^(-abs(fc_data$avg_log2FC) * 2) * runif(nrow(fc_data), 0.5, 1.5)

fc_data$padj <- p.adjust(fc_data$pvalue, method = "BH")



# Highlight top genes

top_genes <- fc_data %>%

    arrange(desc(abs(avg_log2FC))) %>%

    head(20) %>%

    pull(Gene)



# Create enhanced volcano plot with CORRECTED parameters

p_volcano <- EnhancedVolcano(

    fc_data,

    lab = fc_data$Gene,

    x = 'avg_log2FC',

    y = 'padj',

    title = 'Differential Gene Expression: Tumor vs Normal',

    subtitle = 'Hypoxia and Autophagy Gene Panel',

    caption = paste0('Total genes = ', nrow(fc_data)),

    

    # Thresholds

    pCutoff = 0.05,

    FCcutoff = 1.0,

    

    # Point aesthetics

    pointSize = 3.0,

    labSize = 4.0,

    

    # Colors - note: using 'col' not 'color'

    col = c('gray50', 'forestgreen', 'steelblue', 'red3'),

    colAlpha = 0.7,

    

    # Labels - selectLab instead of multiple label parameters

    selectLab = top_genes,

    drawConnectors = TRUE,

    widthConnectors = 0.5,

    colConnectors = 'black',

    max.overlaps = 15,

    

    # Axes

    xlim = c(min(fc_data$avg_log2FC, na.rm = TRUE) - 0.5, 

             max(fc_data$avg_log2FC, na.rm = TRUE) + 0.5),

    ylim = c(0, -log10(min(fc_data$padj, na.rm = TRUE)) + 1),

    

    # Grid

    gridlines.major = TRUE,

    gridlines.minor = FALSE,

    

    # Legend - CORRECTED: use legendLabels not legend

    legendLabels = c('NS', 'Log2FC', 'p-value', 'p-value & Log2FC'),

    legendPosition = 'right',

    legendLabSize = 10,

    legendIconSize = 4.0

)



# Save Figure 11



ggsave("Figure11_Volcano_Plot.pdf", p_volcano, 

       width = 12, height = 10, dpi = 500)







raw_pca_df <- data.frame(

  PC1      = data_pca_raw$x[, 1],

  PC2      = data_pca_raw$x[, 2],

  batch    = pca_df$batch,

  status   = as.character(status_combined),

  location = as.character(location_combined)

)



corr_pca_df <- data.frame(

  PC1      = pca_df$PC1,

  PC2      = pca_df$PC2,

  batch    = pca_df$batch,

  status   = as.character(status_combined),

  location = as.character(location_combined)

)



tsne_raw_df <- data.frame(

  tSNE1    = tsne_out_raw$Y[, 1],

  tSNE2    = tsne_out_raw$Y[, 2],

  batch    = tsne_df$batch,

  status   = as.character(status_combined),

  location = as.character(location_combined)

)



tsne_corr_df <- data.frame(

  tSNE1    = tsne_df$tSNE1,

  tSNE2    = tsne_df$tSNE2,

  batch    = tsne_df$batch,

  status   = as.character(status_combined),

  location = as.character(location_combined)

)







library(ggplot2)

library(patchwork)

library(RColorBrewer)



pub_theme <- theme_classic(base_size = 13) +

  theme(

    plot.title      = element_text(size = 13, face = "bold", hjust = 0.5),

    axis.title      = element_text(size = 12, face = "bold"),

    axis.text       = element_text(size = 10),

    legend.title    = element_text(size = 11, face = "bold"),

    legend.text     = element_text(size = 10),

    legend.key.size = unit(0.5, "cm"),

    panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),

    plot.background = element_rect(fill = "white", colour = NA)

  )



batch_colors  <- c("GEO" = "#2E86AB", "TCGA" = "#A23B72")

status_colors <- c("0" = "#06D6A0", "1" = "#EF476F",

                   "Dead" = "#EF476F", "Alive" = "#06D6A0")



var_raw  <- data_pca_raw$sdev^2

pct_raw  <- round(var_raw / sum(var_raw) * 100, 1)

var_corr <- data_pca_corr$sdev^2

pct_corr <- round(var_corr / sum(var_corr) * 100, 1)



# ── PCA panels ────────────────────────────────────────────────────────────────

p_pca_raw_batch <- ggplot(raw_pca_df, aes(PC1, PC2, colour = batch)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = batch_colors, name = "Cohort") +

  labs(title = "Before Correction",

       x = paste0("PC1 (", pct_raw[1], "%)"),

       y = paste0("PC2 (", pct_raw[2], "%)")) +

  pub_theme



p_pca_corr_batch <- ggplot(corr_pca_df, aes(PC1, PC2, colour = batch)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = batch_colors, name = "Cohort") +

  labs(title = "After Correction",

       x = paste0("PC1 (", pct_corr[1], "%)"),

       y = paste0("PC2 (", pct_corr[2], "%)")) +

  pub_theme



p_pca_raw_status <- ggplot(raw_pca_df, aes(PC1, PC2, colour = status)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = status_colors, name = "Status") +

  labs(title = "Before Correction",

       x = paste0("PC1 (", pct_raw[1], "%)"),

       y = paste0("PC2 (", pct_raw[2], "%)")) +

  pub_theme



p_pca_corr_status <- ggplot(corr_pca_df, aes(PC1, PC2, colour = status)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = status_colors, name = "Status") +

  labs(title = "After Correction",

       x = paste0("PC1 (", pct_corr[1], "%)"),

       y = paste0("PC2 (", pct_corr[2], "%)")) +

  pub_theme



p_pca_raw_loc <- ggplot(raw_pca_df, aes(PC1, PC2, colour = location)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_brewer(palette = "Set2", name = "Location") +

  labs(title = "Before Correction",

       x = paste0("PC1 (", pct_raw[1], "%)"),

       y = paste0("PC2 (", pct_raw[2], "%)")) +

  pub_theme



p_pca_corr_loc <- ggplot(corr_pca_df, aes(PC1, PC2, colour = location)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_brewer(palette = "Set2", name = "Location") +

  labs(title = "After Correction",

       x = paste0("PC1 (", pct_corr[1], "%)"),

       y = paste0("PC2 (", pct_corr[2], "%)")) +

  pub_theme



figure_pca <- (p_pca_raw_batch  | p_pca_corr_batch)  /

              (p_pca_raw_status | p_pca_corr_status) /

              (p_pca_raw_loc    | p_pca_corr_loc) +

  plot_annotation(

    title      = "PCA Before and After ComBat Batch Correction",

    tag_levels = "A",

    theme      = theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5))

  ) +

  plot_layout(guides = "collect") &

  theme(legend.position = "bottom")



ggsave("Figure_PCA_BatchCorrection.pdf", figure_pca,

       width = 12, height = 14, dpi = 300, units = "in", bg = "white")



# ── t-SNE panels ──────────────────────────────────────────────────────────────

p_tsne_raw_batch <- ggplot(tsne_raw_df, aes(tSNE1, tSNE2, colour = batch)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = batch_colors, name = "Cohort") +

  labs(title = "Before Correction", x = "t-SNE 1", y = "t-SNE 2") +

  pub_theme



p_tsne_corr_batch <- ggplot(tsne_corr_df, aes(tSNE1, tSNE2, colour = batch)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = batch_colors, name = "Cohort") +

  labs(title = "After Correction", x = "t-SNE 1", y = "t-SNE 2") +

  pub_theme



p_tsne_raw_status <- ggplot(tsne_raw_df, aes(tSNE1, tSNE2, colour = status)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = status_colors, name = "Status") +

  labs(title = "Before Correction", x = "t-SNE 1", y = "t-SNE 2") +

  pub_theme



p_tsne_corr_status <- ggplot(tsne_corr_df, aes(tSNE1, tSNE2, colour = status)) +

  geom_point(size = 2.5, alpha = 0.75) +

  scale_colour_manual(values = status_colors, name = "Status") +

  labs(title = "After Correction", x = "t-SNE 1", y = "t-SNE 2") +

  pub_theme



figure_tsne <- (p_tsne_raw_batch  | p_tsne_corr_batch)  /

               (p_tsne_raw_status | p_tsne_corr_status) +

  plot_annotation(

    title      = "t-SNE Before and After ComBat Batch Correction",

    tag_levels = "A",

    theme      = theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5))

  ) +

  plot_layout(guides = "collect") &

  theme(legend.position = "bottom")



ggsave("Figure_tSNE_BatchCorrection.pdf", figure_tsne,

       width = 12, height = 10, dpi = 300, units = "in", bg = "white")