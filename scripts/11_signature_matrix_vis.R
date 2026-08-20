# -------------------------------------------------------------------------
#Title: Visualizing the signature matrix
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: Program that visualizes a signature matrix table using pheatmap
#Input files: 
#Output files: 
#Resources consulted:

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

# script ------------------------------------------------------------------


source("scripts/00_libraries.R")

sig_matrix <- read.delim("data/processed/LinearizedSigMatrix.txt")

rownames(sig_matrix) <- sig_matrix$NAME

sig_matrix <- sig_matrix[, -1]

sig_matrix_heatmap <- pheatmap(sig_matrix, scale = "row", clustering_method = "ward.D2", cluster_rows = TRUE,
  cluster_cols = TRUE, show_colnames = TRUE, show_rownames = FALSE, filename = "output/11_sig_vis_output/sig_matrix_heatmap.pdf", width = 6, height = 6)
