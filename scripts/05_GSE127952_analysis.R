# -------------------------------------------------------------------------
#Title: Analysis of agilent GSE127952 Microarray data
#Author: Oliver Kim
#R version: 4.5.1
#Description: Program that loads in human agilent microarray cel files from GEO, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations

# load in and clean data --------------------------------------------------

source("scripts/00_libraries.R")

#Download the supplementary files from the GEO database into a folder
getGEOSuppFiles("GSE127952")
untar("GSE127952/GSE127952_RAW.tar", exdir = "GSE127952/raw_data")

#List files
all_files <- list.files("GSE127952/raw_data", pattern = "\\.txt(\\.gz)?$", full.names = TRUE)
sample_files <- all_files[!gregexpr("GPL|Platform", all_files, ignore.case = TRUE) > 0]

#Green only true since the array is single color
raw_data <- read.maimages(sample_files, source = "agilent", green.only = TRUE)

#Background correct for negative expression values and stabilizes the variance at low intensities
bg_corrected <- limma::backgroundCorrect(raw_data, method = "normexp")

#Normalize the samples between arrays
normalized_data <- normalizeBetweenArrays(bg_corrected, method = "quantile")

#Turn the rownames of the normalized data into probenames
rownames(normalized_data$E) <- normalized_data$genes$ProbeName

#getGEO to pull expression matrix container
gse <- getGEO("GSE127952", GSEMatrix = TRUE)
expression_set <- gse[[1]]

#build a new matrix using your normalized data
new_expr_matrix <- normalized_data$E

#fix the naming convention
cleaned_names <- stringr::str_extract(colnames(new_expr_matrix), "GSM\\d+")
colnames(new_expr_matrix) <- cleaned_names

common_samples <- intersect(colnames(new_expr_matrix), sampleNames(expression_set))
new_expr_matrix <- new_expr_matrix[, common_samples]
expression_set <- expression_set[, common_samples]
common_probes <- intersect(rownames(new_expr_matrix), featureNames(expression_set))

print(paste("Matching probes found:", length(common_probes)))
# Check to ensure it's not 0 before proceeding
if(length(common_probes) == 0) {
  stop("Zero overlapping probes found. Check rownames(new_expr_matrix) vs featureNames(expression_set)")
}

#subset both
new_expr_matrix <- new_expr_matrix[common_probes, ]
expression_set <- expression_set[common_probes, ]

#inject matrix back into ExpressionSet
exprs(expression_set) <- new_expr_matrix

#fetches the platform annotation data
gpl <- getGEO("GPL20995") 
data <- Table(gpl)
 
# Extract the probe IDs from the expression matrix and align annotation 
probe_ids <- rownames(exprs(expression_set))
matched_indices <- match(probe_ids, data$ID)
aligned_annotation <- data[matched_indices, ]

if ("GENE_NAME" %in% colnames(aligned_annotation)) {
  colnames(aligned_annotation)[colnames(aligned_annotation) == "GENE_NAME"] <- "SYMBOL"
} else if ("GENE_SYMBOL" %in% colnames(aligned_annotation)) {
  colnames(aligned_annotation)[colnames(aligned_annotation) == "GENE_SYMBOL"] <- "SYMBOL"
}

colnames(aligned_annotation)[colnames(aligned_annotation) == "ID"] <- "PROBEID"
rownames(aligned_annotation) <- probe_ids
fData(expression_set) <- aligned_annotation

# streamlined prefiltering ------------------------------------------------
#retrieve the feature-level data (fData) from the manfiltered set, which contains the useful part we're interested in
anno_df <- fData(expression_set)

desc_col_name <- "DESCRIPTION"

desc_text <- anno_df[[desc_col_name]]

# Breakdown logical conditions
is_na_or_empty   <- is.na(anno_df$SYMBOL) | anno_df$SYMBOL == ""
is_unmapped_dash <- anno_df$SYMBOL == "---" | desc_text == "---"
is_pseudo_or_ace <- grepl("PREDICTED|uncharacterized|pseudogene", desc_text, ignore.case = TRUE)

# Master mask logic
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

saveRDS(anno_final, file = "data_intermediate/05_anno_final_gse127952.rds")
