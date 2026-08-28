# -------------------------------------------------------------------------
#Title: Analysis of SjD and nonSjD ClariomD Novel Microarray data
#Author: Oliver Kim
#R version: 4.5.1
#Description: Program that loads in human clariomd microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations

# Load in and normalize ------------------------------------------------------------

source("scripts/00_libraries.R")

#load in .CEL files
cel_folder <- "data/raw/clariomd_data"
cel_files <- list.celfiles(cel_folder, full.names = TRUE)

#read in, normalize, and annotate files
raw_data <- read.celfiles(cel_files)
expression_set <- oligo::rma(raw_data)
expression_set <- annotateEset(expression_set, pd.clariom.d.human)

# Prefiltering ------------------------------------------------------------

anno_df <- fData(expression_set)

#set descriptive text to
desc_col_name <- "GENENAME"
desc_text <- anno_df[[desc_col_name]]

#various filtering criteria, return true or false depending on if pass or fail
is_na_or_empty   <- is.na(anno_df$SYMBOL) | anno_df$SYMBOL == ""
is_unmapped_dash <- anno_df$SYMBOL == "---" | desc_text == "---"
is_pseudo_or_ace <- grepl("AceView|pseudogene|uncharacterized|novel transcript", desc_text, ignore.case = TRUE)

#combine all filters and make a mask, then filter
valid_gene_mask <- !is_na_or_empty & !is_unmapped_dash & !is_pseudo_or_ace
eset_filtered   <- expression_set[valid_gene_mask, ]
eset_garbage <- expression_set[!valid_gene_mask, ]

# Probe Collapsing by Highest Mean Signal
expr_mat     <- exprs(eset_filtered)
gene_symbols <- fData(eset_filtered)$SYMBOL
probe_means  <- rowMeans(expr_mat)

selected_probes <- tapply(seq_along(gene_symbols), gene_symbols, function(idx) {
  idx[which.max(probe_means[idx])]
})

anno_final <- eset_filtered[as.vector(selected_probes), ]

#Validation that the prefiltering is actually doing what we think it does
print("Prefiltering Tests")
cat(sprintf("Initial Total Probes: %d\n", nrow(expression_set)))
cat(sprintf("NA or empty symbols: %d\n", sum(is_na_or_empty, na.rm = TRUE)))
cat(sprintf("Unmapped ('---') entries: %d\n", sum(is_unmapped_dash & !is_na_or_empty, na.rm = TRUE)))
cat(sprintf("Pseudogenes / AceView entries: %d\n", sum(is_pseudo_or_ace & !is_na_or_empty & !is_unmapped_dash, na.rm = TRUE)))
cat(sprintf("Total Probes Masked Out: %d\n", sum(!valid_gene_mask)))
cat(sprintf("Probes Retained Post-Masking: %d\n", nrow(eset_filtered)))
cat(sprintf("Redundant multi-mapping probes cut: %d\n", nrow(eset_filtered) - nrow(anno_final)))
cat(sprintf("Final Unique Gene Count (anno_final): %d\n", nrow(anno_final)))

dir.create("data_intermediate", showWarnings = FALSE)
saveRDS(anno_final, file = "data_intermediate/01_anno_final_clariomd.rds")