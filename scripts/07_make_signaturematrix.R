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

#Read the h5ad file directly using anndata
adata <- read_h5ad("data/processed/salivaryscrna.h5ad")

#Extract the log-normalized expression matrix and transpose it
#Usually, cibersort takes the raw data, but it can correct it itself. Trying to extract raw data created a nonfunction matrix.
expr_matrix <- Matrix::t(adata$X)
rownames(expr_matrix) <- rownames(adata$var)

# The cell names are stored in the row names of the 'obs' data frame
colnames(expr_matrix) <- rownames(adata$obs)

#Pull the cell metadata (this includes your cell_type column)
meta_data <- as.data.frame(adata$obs)

#Create a clean Seurat object directly from the matrix and metadata
seu <- CreateSeuratObject(counts = expr_matrix, meta.data = meta_data)
DefaultAssay(seu) <- "RNA"
Idents(seu) <- "cell_type"

#remove any labels that will mess up cibersort 
bad_labels <- c("Unknown", "Unassigned", "NA", "")
labels_to_remove <- intersect(bad_labels, levels(Idents(seu)))
if (length(labels_to_remove) > 0) {
  seu <- subset(seu, idents = labels_to_remove, invert = TRUE)
}

#downsample to 300 cells per phenotype to keep file size manageable for the web portal
seu_sub <- subset(seu, downsample = 300)
raw_counts <- LayerData(seu_sub, assay = "RNA", layer = "counts")
final_df <- as.data.frame(as.matrix(raw_counts))
final_df$EnsemblID <- rownames(final_df)

#map to ensembl id
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_map <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = final_df$EnsemblID,
  mart = mart
)

#merge ensemble mapping with the dataframe
final_df <- merge(gene_map, final_df, by.x = "ensembl_gene_id", by.y = "EnsemblID")
final_df$ensembl_gene_id <- NULL
colnames(final_df)[colnames(final_df) == "hgnc_symbol"] <- "GeneSymbol"

#remove genes without symbols
final_df <- final_df[final_df$GeneSymbol != "" & !is.na(final_df$GeneSymbol), ]
counts_only <- as.matrix(final_df[, setdiff(colnames(final_df), "GeneSymbol")])

#combine counts for duplicate symbols
agg_counts <- rowsum(counts_only, group = final_df$GeneSymbol)

#apply the aggregated count processing to the dataframe
final_df_clean <- data.frame(GeneSymbol = rownames(agg_counts), agg_counts, check.names = FALSE)

#convert barcodes to cell types
cell_barcodes <- colnames(final_df_clean)[-1]
cell_types <- as.character(seu_sub@meta.data[cell_barcodes, "cell_type"])

#fix cell type naming so it doesn't mess up cibersort delim (debug)
cell_types_clean <- gsub("[ \\.]", "_", cell_types)
colnames(final_df_clean) <- c("GeneSymbol", cell_types_clean)

#save to a table
write.table(final_df_clean, file = "output/07_sig_matrix_output/msg_reference_matrix_template.txt", 
            sep = "\t", quote = FALSE, row.names = FALSE)