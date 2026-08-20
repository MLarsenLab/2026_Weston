# -------------------------------------------------------------------------
#Title: Mixture file preparation
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: 
#Resources consulted:

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

# script ------------------------------------------------------------------

source("scripts/00_libraries.R")

#Create the matrix
cibersort_matrix <- expr_batchcorrected

#linearize the log transformed data
cibersort_linear <- 2^cibersort_matrix

#clean symbols to remove delim symbols (debug)
clean_symbols <- rownames(cibersort_linear)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear) <- clean_symbols

#Save the file as a tab deliminated table for CIBERSORTx
write.table(cibersort_linear, file = "output/06_mixture_output/merged_mixture_final.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)