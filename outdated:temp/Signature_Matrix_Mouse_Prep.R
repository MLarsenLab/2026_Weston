library(biomaRt)
library(Seurat)


install.packages("Seurat")
install.packages("SeuratDisk")

library(Seurat)
library(SeuratDisk)

# 1. Read the 10x .h5 file
counts <- Read10X_h5("/Users/oliverkim/salivaryscrna.h5")

# 2. Create a Seurat object
seurat_obj <- CreateSeuratObject(counts = counts, project = "Adult_Dataset")

DefaultAssay(seu) <- "RNA"
Idents(seu) <- "cell_type"

# 2. DOWNSAMPLE to avoid massive file sizes (CIBERSORTx portal has limits)
# 300 cells per phenotype is generally more than enough to capture variance
# ==========================================
# 2. REQUIREMENT: "Remove any non-assigned cells"
# ==========================================
# Define the bad labels we want to catch
bad_labels <- c("Unknown", "Unassigned", "NA", "")

# Check which of these bad labels actually exist in your dataset
labels_to_remove <- intersect(bad_labels, levels(Idents(seu)))

# Only run the subset removal if we actually found bad labels
if (length(labels_to_remove) > 0) {
  seu <- subset(seu, idents = labels_to_remove, invert = TRUE)
}

# Downsample to 300 cells per phenotype to keep file size manageable for the web portal
seu_sub <- subset(seu, downsample = 300)

# 3. Extract RAW single-cell counts (Seurat v5 syntax)
raw_counts <- LayerData(seu_sub, assay = "RNA", layer = "counts")

# Convert to dataframe and preserve rownames
final_df <- as.data.frame(as.matrix(raw_counts))
final_df$EnsemblID <- rownames(final_df)

# 4. Map Ensembl IDs to Gene Symbols
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_map <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = final_df$EnsemblID,
  mart = mart
)

# Merge and organize
final_df <- merge(gene_map, final_df, by.x = "ensembl_gene_id", by.y = "EnsemblID")
final_df$ensembl_gene_id <- NULL
colnames(final_df)[colnames(final_df) == "hgnc_symbol"] <- "GeneSymbol"

# Remove missing entries (blank or NA gene symbols)
final_df <- final_df[final_df$GeneSymbol != "" & !is.na(final_df$GeneSymbol), ]

# Fast aggregation to sum counts for duplicate Gene Symbols
counts_only <- as.matrix(final_df[, setdiff(colnames(final_df), "GeneSymbol")])
agg_counts <- rowsum(counts_only, group = final_df$GeneSymbol)

# Rebuild dataframe. check.names = FALSE prevents R from altering duplicate column names later
final_df_clean <- data.frame(GeneSymbol = rownames(agg_counts), agg_counts, check.names = FALSE)

# 
# Extract the exact cell type for every single cell barcode currently in the dataframe
cell_barcodes <- colnames(final_df_clean)[-1]
cell_types <- as.character(seu_sub@meta.data[cell_barcodes, "cell_type"])

# Clean cell type names (replace spaces with underscores to ensure clean parsing)
cell_types_clean <- gsub("[ \\.]", "_", cell_types)

# Apply the exact, duplicated phenotypic labels to Row 1
colnames(final_df_clean) <- c("GeneSymbol", cell_types_clean)

write.table(final_df_clean, file = "sc_reference_matrix_final.txt", 
            sep = "\t", quote = FALSE, row.names = FALSE)