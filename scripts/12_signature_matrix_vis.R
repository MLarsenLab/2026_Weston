# -------------------------------------------------------------------------
#Title: Visualizing the signature matrix
#Author: Oliver Kim
#R version: 4.5.1
# Dependencies ------------------------------------------------------------

source("scripts/00_libraries.R")
#Downloaded Signature Matrix
sig_matrix <- read.delim("data/processed/LinearizedSigMatrix.txt")

# script ------------------------------------------------------------------

rownames(sig_matrix) <- sig_matrix$NAME

sig_matrix <- sig_matrix[, -1]

sig_matrix_heatmap <- pheatmap(sig_matrix, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_rows = TRUE,
                               cluster_cols = TRUE, 
                               show_colnames = TRUE, 
                               show_rownames = FALSE, 
                               filename = "output/12_sig_vis_output/sig_matrix_heatmap.pdf", 
                               width = 6, 
                               height = 6)
