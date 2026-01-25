# Differential Expression Analysis of Genes using DESeq2
# Author: Generated for RNA-seq analysis
# Date: January 2026

# Load required libraries
# Install if needed: install.packages("BiocManager"); BiocManager::install("DESeq2")
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(dplyr)

# Set working directory (adjust as needed)
setwd(getwd())

# 1. SIMULATE RNA-seq COUNT DATA
# In real analysis, you would load your own count matrix and metadata
set.seed(123)

# Create simulated count data (genes x samples)
n_genes <- 1000
n_samples <- 12
gene_names <- paste0("Gene_", sprintf("%04d", 1:n_genes))
sample_names <- paste0("Sample_", 1:n_samples)

# Simulate count matrix with some differential expression
count_matrix <- matrix(
  rnbinom(n_genes * n_samples, size = 10, mu = 100),
  nrow = n_genes,
  ncol = n_samples
)

# Add differential expression to some genes (first 100 genes)
de_genes_idx <- 1:100
for (i in de_genes_idx) {
  # Higher expression in treatment group (samples 7-12)
  count_matrix[i, 7:12] <- round(count_matrix[i, 7:12] * runif(6, 2, 5))
}

rownames(count_matrix) <- gene_names
colnames(count_matrix) <- sample_names

# Ensure count matrix contains only integers
count_matrix <- round(count_matrix)
storage.mode(count_matrix) <- "integer"

# 2. CREATE SAMPLE METADATA
sample_info <- data.frame(
  sample_id = sample_names,
  condition = factor(c(rep("Control", 6), rep("Treatment", 6))),
  batch = factor(rep(c("Batch1", "Batch2"), 6)),
  stringsAsFactors = FALSE
)
rownames(sample_info) <- sample_names

print("Sample Information:")
print(sample_info)

# 3. CREATE DESeq2 DATASET
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ batch + condition  # Include batch as covariate
)

# Filter low count genes (optional)
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

print(paste("Number of genes after filtering:", nrow(dds)))

# 4. PERFORM DIFFERENTIAL EXPRESSION ANALYSIS
dds <- DESeq(dds)

# Get results
res <- results(dds, contrast = c("condition", "Treatment", "Control"))
res <- res[order(res$padj),]  # Sort by adjusted p-value

# Summary of results
print("Differential Expression Results Summary:")
summary(res)

# 5. EXTRACT SIGNIFICANT GENES
alpha <- 0.05  # FDR threshold
lfc_threshold <- 1  # Log fold change threshold

significant_genes <- subset(res, padj < alpha & abs(log2FoldChange) > lfc_threshold)
print(paste("Number of significantly differentially expressed genes:", nrow(significant_genes)))

# Upregulated and downregulated genes
upregulated <- subset(res, padj < alpha & log2FoldChange > lfc_threshold)
downregulated <- subset(res, padj < alpha & log2FoldChange < -lfc_threshold)

print(paste("Upregulated genes:", nrow(upregulated)))
print(paste("Downregulated genes:", nrow(downregulated)))

# 6. VISUALIZATION

# A. Volcano Plot
tryCatch({
  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  res_df$significant <- ifelse(res_df$padj < alpha & abs(res_df$log2FoldChange) > lfc_threshold, 
                             "Significant", "Not Significant")
  
  volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = significant), alpha = 0.6) +
    scale_color_manual(values = c("Not Significant" = "gray", "Significant" = "red")) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed") +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
    labs(title = "Volcano Plot - Differential Expression Analysis",
         x = "Log2 Fold Change",
         y = "-Log10(Adjusted P-value)") +
    theme_minimal()
  
  print(volcano_plot)
  ggsave("volcano_plot.png", volcano_plot, width = 10, height = 8)
  cat("Volcano plot saved successfully!\n")
}, error = function(e) {
  cat("Error creating volcano plot:", e$message, "\n")
})

# B. MA Plot
tryCatch({
  png("ma_plot.png", width = 800, height = 600)
  plotMA(res, main = "MA Plot", ylim = c(-5, 5))
  dev.off()
  cat("MA plot saved successfully!\n")
}, error = function(e) {
  cat("Error creating MA plot:", e$message, "\n")
})

# C. Heatmap of top differential genes
# Get top 50 most significant genes
top_genes <- head(rownames(significant_genes), 50)

if (length(top_genes) > 0) {
  tryCatch({
    # Get normalized counts
    norm_counts <- counts(dds, normalized = TRUE)
    top_gene_counts <- norm_counts[top_genes, ]
    
    # Log transform for visualization
    log_counts <- log2(top_gene_counts + 1)
    
    # Create heatmap
    png("heatmap.png", width = 1000, height = 800)
    pheatmap(log_counts,
             scale = "row",
             clustering_distance_rows = "euclidean",
             clustering_distance_cols = "euclidean",
             annotation_col = sample_info["condition"],
             main = "Heatmap of Top 50 Differentially Expressed Genes",
             fontsize = 8,
             show_rownames = TRUE)
    dev.off()
    cat("Heatmap saved successfully!\n")
  }, error = function(e) {
    cat("Error creating heatmap:", e$message, "\n")
  })
} else {
  cat("No significant genes found for heatmap.\n")
}

# D. PCA Plot
tryCatch({
  vsd <- vst(dds, blind = FALSE)  # Variance stabilizing transformation
  pca_plot <- plotPCA(vsd, intgroup = "condition") + 
    ggtitle("PCA Plot - Sample Clustering")
  print(pca_plot)
  ggsave("pca_plot.png", pca_plot, width = 10, height = 8)
  cat("PCA plot saved successfully!\n")
}, error = function(e) {
  cat("Error creating PCA plot:", e$message, "\n")
})

# 7. EXPORT RESULTS
write.csv(as.data.frame(res), "differential_expression_results.csv", row.names = TRUE)
write.csv(as.data.frame(significant_genes), "significant_genes.csv", row.names = TRUE)

# Save workspace
save.image("differential_expression_analysis.RData")

# 8. GENE ONTOLOGY ENRICHMENT (Optional - requires additional packages)
# Uncomment and modify as needed:
# library(clusterProfiler)
# library(org.Hs.eg.db)  # For human genes
# 
# # Convert gene symbols to Entrez IDs
# significant_gene_list <- rownames(significant_genes)
# 
# # GO enrichment analysis
# ego <- enrichGO(gene = significant_gene_list,
#                 OrgDb = org.Hs.eg.db,
#                 ont = "BP",
#                 pAdjustMethod = "BH",
#                 pvalueCutoff = 0.01,
#                 qvalueCutoff = 0.05,
#                 readable = TRUE)
# 
# head(ego)

print("Differential expression analysis completed!")
print("Results saved to:")
print("- differential_expression_results.csv")
print("- significant_genes.csv")
print("- differential_expression_analysis.RData")