# -------------------------------------------------------------------------
#Title: Mixture file preparation
#Author: Oliver Kim
#R version: 4.5.1
# Dependencies ------------------------------------------------------------

source("scripts/00_libraries.R")

#Batch-corrected merged dataset expr_ dataframe
expr_batchcorrected <- readRDS("data_intermediate/06_expr_batchcorrected")

# script ------------------------------------------------------------------

#Create the matrix
cibersort_matrix <- expr_batchcorrected

#linearize the log transformed data
cibersort_linear <- 2^cibersort_matrix

#clean symbols to remove delim symbols (debug)
clean_symbols <- rownames(cibersort_linear)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear) <- clean_symbols

#Save the file as a tab deliminated table for CIBERSORTx
write.table(cibersort_linear, file = "output/07_mixture_output/merged_mixture_final.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)