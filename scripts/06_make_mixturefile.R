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

#After running a given analysis/prefiltering pipeline for either platform (Agilent/Affymetrix)
#run this code and change the filename accordingly to save as a tab deliminated text file
#with the rownames being the gene symbols and the columns being the samples.

#Each entry is the relinearized version of the log transformed data

#Create the matrix and replace probe IDs with Gene Symbols
cibersort_matrix <- expr_batchcorrected

#CIBERSORTx wants non log transformed data (which is what RMA does)
#I think CIBERSORTx might do this for you if the data looks log transformed, but it is
#preferable to have better reproducibility
cibersort_linear <- 2^cibersort_matrix

clean_symbols <- rownames(cibersort_linear)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear) <- clean_symbols

#Save the file as a tab deliminated table for CIBERSORTx
write.table(cibersort_linear, file = "output/06_mixture_output/merged_mixture2_broad_combat.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)