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

sig_matrix <- read.delim("data/processed/MSG_signature_matrix.txt")

rownames(sig_matrix) <- sig_matrix$NAME

sig_matrix <- sig_matrix[, -1]

sig_matrix_heatmap <- pheatmap(sig_matrix, filename = "output/signature_matrix_heatmap.png", scale = "row", clustering_method = "ward.D2", cluster_rows = TRUE,
  cluster_cols = TRUE, show_colnames = TRUE, show_rownames = FALSE, main = "CIBERSORTx MSG Signature Matrix")
  
ggsave("output/11_sig_vis_output/sig_matrix_heatmap.pdf", plot = sig_matrix_heatmap, width = 8, height = 6, useDingbats = FALSE)