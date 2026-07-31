# -------------------------------------------------------------------------
#Title: Analysis of GEO SjD and nonSjD HGU133 Microarray data
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: Program that loads in human clariomd microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations
#Input files: data/raw/hgu_data (folder of sequential .cel files)
#Output files: 
#Resources consulted:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706
#Gemini 3.1, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html were employed in 
#helping draft, test, and debug this program. 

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