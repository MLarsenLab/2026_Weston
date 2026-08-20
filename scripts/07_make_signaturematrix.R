# -------------------------------------------------------------------------
#Title: Preparation of a minor salivary gland signature matrix for cibersortx
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/24/26
#R version: 4.5.1
#Description: Loads in an MSG scRNAseq h5ad file from the Oral and Craniofacial cell atlas
#             and preprocesses it for CIBERSORTx 'Create a Signature Matrix' upload
#Input files:
#data/processed/salivaryscrna.h5ad
#Output files: 
#utput/07_sig_matrix_output/msg_reference_matrix_template.txt
#Resources consulted:
#CIBERSORTx website guidelines, Gemini 3.1 was employed in helping draft, test, and debug this program. 

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

# script ------------------------------------------------------------------


source("scripts/00_libraries.R")

#read the h5ad file directly using anndata
adata <- read_h5ad("data/processed/salivaryscrna.h5ad")

#extract linearized data
raw_mat <- expm1(adata$X)

# Transpose and convert explicit sparse matrix format
expr_matrix <- Matrix::t(raw_mat)
expr_matrix <- as(expr_matrix, "CsparseMatrix") 

# 2. Check DIMENSIONS instead of names (because names are currently NULL)
stopifnot(nrow(adata$var) == nrow(expr_matrix))
stopifnot(nrow(adata$obs) == ncol(expr_matrix))

# 3. Assign the names safely
rownames(expr_matrix) <- rownames(adata$raw$var)
colnames(expr_matrix) <- rownames(adata$obs)

meta_data <- as.data.frame(adata$obs)
rownames(meta_data) <- rownames(adata$obs)

# Create Seurat object with true raw counts
seu <- CreateSeuratObject(counts = expr_matrix, meta.data = meta_data)
DefaultAssay(seu) <- "RNA"
Idents(seu) <- "cell_type"

#remove any labels that will mess up cibersort 
seu <- subset(seu, cells = colnames(seu)[!is.na(seu$cell_type)])
bad_labels <- c("Unknown", "Unassigned", "NA", "")
labels_to_remove <- intersect(bad_labels, levels(Idents(seu)))
if (length(labels_to_remove) > 0) {
  seu <- subset(seu, idents = labels_to_remove, invert = TRUE)
}

#check which cell types undersample
table(seu$cell_type)

#check if the filtering worked
stopifnot(!any(is.na(seu$cell_type)))
stopifnot(!any(seu$cell_type == ""))

#downsample seurat object to 300 cells per phenotype to keep file size manageable
set.seed(1234)
seu_sub <- subset(seu, downsample = 300)
raw_counts <- LayerData(seu_sub, assay = "RNA", layer = "counts")

final_df <- as.data.frame(as.matrix(raw_counts), check.names = FALSE)
final_df$EnsemblID <- rownames(final_df)

#map EnsembleIDs to gene symbols per CIBERSORTx requirement
gene_map_vec <- mapIds(org.Hs.eg.db, keys = final_df$EnsemblID, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

final_df$GeneSymbol <- gene_map_vec[final_df$EnsemblID]

#log mapping attrition before filtering
n_total   <- nrow(final_df)
n_mapped  <- sum(!is.na(final_df$GeneSymbol) & final_df$GeneSymbol != "")
n_dropped <- n_total - n_mapped
message(sprintf(
  "Ensembl -> Symbol mapping: %d / %d genes mapped (%.1f%%); %d dropped (no symbol).",
  n_mapped, n_total, 100 * n_mapped / n_total, n_dropped
))

# Check for genes mapping to multiple original Ensembl IDs producing suspicious near-duplicates
# (multiVals="first" silently discards ambiguous mappings — verify it's not systematic)
dup_symbols <- gene_map_vec[duplicated(gene_map_vec) & !is.na(gene_map_vec)]
length(unique(dup_symbols))  # how many symbols are hit by >1 Ensembl ID

final_df <- final_df[!is.na(final_df$GeneSymbol) & final_df$GeneSymbol != "", ]

#remove ensemble id column
final_df$EnsemblID <- NULL

#combine counts for duplicate symbols
counts_only <- as.matrix(final_df[, setdiff(colnames(final_df), "GeneSymbol")])
agg_counts <- rowsum(counts_only, group = final_df$GeneSymbol)

message(sprintf(
  "Symbol aggregation: %d mapped gene entries collapsed into %d unique gene symbols (%d duplicates merged).",
  nrow(final_df), nrow(agg_counts), nrow(final_df) - nrow(agg_counts)
))

#apply the aggregated count processing to the dataframe
final_df_clean <- data.frame(GeneSymbol = rownames(agg_counts), agg_counts, check.names = FALSE)

#convert barcodes to cell types from the metadata
cell_barcodes <- colnames(final_df_clean)[-1]
cell_types <- as.character(seu_sub@meta.data[cell_barcodes, "cell_type"])

#fix cell type naming so it doesn't mess up cibersort delim (debug)
cell_types_clean <- gsub("[ \\.]", "_", cell_types)
colnames(final_df_clean) <- c("GeneSymbol", cell_types_clean)

# No duplicate gene symbols should remain
stopifnot(!anyDuplicated(final_df_clean$GeneSymbol))

# No NA/negative/non-finite values anywhere in the count matrix
count_mat_check <- as.matrix(final_df_clean[, -1])
stopifnot(!anyNA(count_mat_check))
stopifnot(all(is.finite(count_mat_check)))
stopifnot(all(count_mat_check >= 0))

# Column names shouldn't contain characters CIBERSORTx's parser tends to choke on
bad_chars <- grepl("[\t\r\n\"]", colnames(final_df_clean))
stopifnot(!any(bad_chars))

# Every declared cell type actually got representation
stopifnot(all(table(cell_types_clean) > 0))

#save to a table, no row names so as to not duplicate gene symbol column
write.table(final_df_clean, file = "output/07_sig_matrix_output/ref_matrix.txt", 
            sep = "\t", quote = FALSE, row.names = FALSE)

# old code ----------------------------------------------------------------


# 
# #Extract the log-normalized expression matrix and transpose it
# #Usually, cibersort takes the raw data, but it can correct it itself. Trying to extract raw data created a nonfunction matrix.
# expr_matrix <- Matrix::t(adata$X)
# rownames(expr_matrix) <- rownames(adata$var)
# 
# # The cell names are stored in the row names of the 'obs' data frame
# colnames(expr_matrix) <- rownames(adata$obs)
# 
# #Pull the cell metadata (this includes your cell_type column)
# meta_data <- as.data.frame(adata$obs)
# 
# #Create a clean Seurat object directly from the matrix and metadata
# seu <- CreateSeuratObject(counts = expr_matrix, meta.data = meta_data)