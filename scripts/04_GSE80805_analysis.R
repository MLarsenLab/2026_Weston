# -------------------------------------------------------------------------
#Title: Analysis of GEO SjD and nonSjD HGU219 Microarray data
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: Program that loads in human gse80805 microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations

#Resources consulted:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706
#Gemini 3.1, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html were employed in 
#helping draft, test, and debug this program. 

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included


# Load in and clean data-------------------------------------------------------------------------

source("scripts/00_libraries.R")

#load in .CEL files
cel_folder <- "data/raw/GSE80805_RAW"
cel_files <- list.celfiles(cel_folder, full.names = TRUE)

#read in, normalize, and annotate the files
raw_data <- read.celfiles(cel_files)
expression_set <- oligo::rma(raw_data)
expression_set <- annotateEset(expression_set, hgu219.db)

# streamlined prefiltering ------------------------------------------------

anno_df <- fData(expression_set)

# Dynamic fallback for description column
desc_col_name <- "GENENAME"

desc_text <- anno_df[[desc_col_name]]

# Breakdown logical conditions
is_na_or_empty   <- is.na(anno_df$SYMBOL) | anno_df$SYMBOL == ""
is_unmapped_dash <- anno_df$SYMBOL == "---" | desc_text == "---"
is_pseudo_or_ace <- grepl("uncharacterized|pseudogene", desc_text, ignore.case = TRUE)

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
anno_final_gse80805 <- anno_final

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


#we don't care too much about the following code

# limma differential expression analysis -------------------------

#define groups (organize in folder beforehand)
groups <- factor(c(rep("SjD", 2), rep("Non", 2)))
design <- model.matrix(~0 + groups)
colnames(design) <- levels(groups)
contrast.matrix <- makeContrasts(SjDvsHealthy = SjD - Non, levels = design)

#fit the linear model to the data
datafit <- contrasts.fit(lmFit(anno_final, design), contrast.matrix)
datafit <- eBayes(datafit)
results <- topTable(datafit, coef = 1, number = Inf, adjust.method = "BH")

# GSEA --------------------------------------------------------------------

ranked_genes <- setNames(results$t, results$SYMBOL)
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

set.seed(1234)

m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g, pAdjustMethod = "BH", eps = 0)

# leading edge analysis part 1 --------------------------------------------

leading_edges <- setNames(lapply(gsea_res_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_df$Description)
gene_freq <- sort(table(unlist(leading_edges)), decreasing = TRUE)
gene_freq_df <- data.frame(SYMBOL = names(gene_freq), pathway_count = as.integer(gene_freq), stringsAsFactors = FALSE)
gene_freq_df$pathways <- sapply(gene_freq_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges))
paste(pathways, collapse = "; ")})

# visualizations and plots ------------------------------------------------

#visualize the hallmark enriched pathways by gene ratio using dotplot function
GSE80805_gsea_dotplot <- enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/04_GSE80805GSE80805_output/GSE80805_gsea_dotplot.pdf", plot = GSE80805_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
GSE80805_gsea_ridgeplot <- ridgeplot(gsea_res) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/04_GSE80805GSE80805_output/GSE80805_gsea_ridgeplot.pdf", plot = GSE80805_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), base_size = 9)
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
                                                   legend.text = element_text(size = 5))
ggsave("output/04_GSE80805GSE80805_output/GSE80805_gsea_fullgseaplot.pdf", plot = full_gsea_plot, width = 8, height = 6, useDingbats = FALSE)

# leading edge -> plotting ------------------------------------------------

#Constructs the list of edges for the connected graph
edge_list <- gene_freq_df

#Filter for genes that are included in 4 or more hallmark pathways
edge_list <- filter(edge_list, pathway_count >= 4)

#Keep only the columns needed for the network
edge_list <- dplyr::select(edge_list, SYMBOL, pathways)

#Split the semicolon-separated pathways into multiple rows
edge_list <- separate_rows(edge_list, pathways, sep = ";\\s*")

#Format as an edge list (Source = Pathway, Target = Gene)
edge_list <- dplyr::select(edge_list, from = pathways, to = SYMBOL)

#Remove any NA or empty strings just in case
edge_list <- filter(edge_list, from != "", !is.na(from))

#Create an igraph object from the edge list
cnet_graph <- graph_from_data_frame(edge_list, directed = FALSE)

#Add a node attribute to distinguish between Pathways and Genes
#This allows us to color and size them differently in the plot
V(cnet_graph)$type <- ifelse(V(cnet_graph)$name %in% edge_list$from, "Pathway", "Gene")

#Fruchterman-Reingold (fr)
fr_graph <- ggraph(cnet_graph_obj, layout = "fr") + geom_edge_link(alpha = 0.4, color = "gray50") +
  geom_node_point(aes(color = type, size = type)) +
  geom_node_text(aes(label = name), repel = TRUE, box.padding = 0.5, size = 2, max.overlaps = 15) +
  scale_color_manual(values = c("Pathway" = "#B8860B", "Gene" = "#808080")) +
  scale_size_manual(values = c("Pathway" = 5, "Gene" = 3)) +
  theme_void() +
  labs(title = "Gene-Pathway Concept Network (cnet) for GSEA Leading Edge, n=12",
       subtitle = "Core-enriched genes associated with 4 or more hallmark pathways",
       color = "Node Type",
       size = "Node Type")

ggsave("output/04_GSE80805GSE80805_output/GSE80805_fr_leadingedge_graph.pdf", plot = fr_graph, width = 8, height = 6, useDingbats = FALSE)

# principle component analysis --------------------------------------------

#Extract expression values from your expression_set
expr_matrix <- exprs(anno_final)

#Transpose the matrix so the rows and columns are flipped (samples = rows, genes = columns)
pca_data <- t(expr_matrix)

#Run PCA
pca_res <- prcomp(pca_data, center = TRUE, scale. = FALSE)

#Calculate percentage of variance for each component
var_explained <- pca_res$sdev^2 / sum(pca_res$sdev^2)

#Create a dataframe for plotting
pca_df <- data.frame(PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], Group = groups) 
pca_df$sample_names <- basename(cel_files)

#generate PCA of samples
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) + geom_point(size = 3) +
  geom_text_repel(aes(label = sample_names), size = 3, max.overlaps = Inf) +
  theme_minimal() +
  labs(x = paste0("PC1: ", round(var_explained[1]*100, 1), "% variance"),
    y = paste0("PC2: ", round(var_explained[2]*100, 1), "% variance"))
ggsave("output/04_GSE80805GSE80805_output/GSE80805_pca.pdf", plot = pca_plot, width = 8, height = 6, useDingbats = FALSE)

# clustered heatmap with dendogram ----------------------------------------

#Calculate variance for each gene (row)
gene_variance <- apply(exprs(anno_final), 1, var)

#Select the top 1000 most variable genes (to save memory)
top_genes_heatmap <- exprs(anno_final)[order(gene_variance, decreasing = TRUE)[1:1000], ]

#Create the heatmap with this filtered, manageable dataset
GSE80805heatmap <- pheatmap(top_genes_heatmap, scale = "row", clustering_method = "ward.D2",show_rownames = FALSE)
ggsave("output/04_GSE80805GSE80805_output/GSE80805_clustered_heatmap.pdf", plot = GSE80805heatmap, width = 8, height = 6, useDingbats = FALSE)
# overrepresentation analysis  --------------------------------------------


# sig_genes_up <- results %>%
#   filter(adj.P.Val < 0.05 & logFC > 1)
# 
# sig_genes_down <- results %>%
#   filter(adj.P.Val < 0.05 & logFC < -1)
# 
# # Extract and map the unique Entrez IDs for the significant genes
# sig_entrez <- bitr(unique(sig_genes_up$SYMBOL), 
#                    fromType = "SYMBOL", 
#                    toType = "ENTREZID", 
#                    OrgDb = org.Hs.eg.db)$ENTREZID
# sig_entrez2 <- bitr(unique(sig_genes_down$SYMBOL), 
#                    fromType = "SYMBOL", 
#                    toType = "ENTREZID", 
#                    OrgDb = org.Hs.eg.db)$ENTREZID
# 
# ora_go_up <- enrichGO(gene          = sig_entrez,
#                    OrgDb         = org.Hs.eg.db,
#                    ont           = "BP",  # BP = Biological Process, MF = Molecular Function, CC = Cellular Component
#                    pAdjustMethod = "BH",
#                    pvalueCutoff  = 0.05,
#                    qvalueCutoff  = 0.05,
#                    readable      = TRUE)  # Automatically maps Entrez back to Gene Symbol for readable plots
# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go_up, showCategory = length(all_gene_symbols)) + 
#   labs(title = "(Moutsopoulos) Overenriched GO Biological Processes in the Significant DEGs (n=10)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))
# 
# 
# ora_go_down <- enrichGO(gene          = sig_entrez2,
#                       OrgDb         = org.Hs.eg.db,
#                       ont           = "BP",  # BP = Biological Process, MF = Molecular Function, CC = Cellular Component
#                       pAdjustMethod = "BH",
#                       pvalueCutoff  = 0.05,
#                       qvalueCutoff  = 0.05,
#                       readable      = TRUE)  # Automatically maps Entrez back to Gene Symbol for readable plots
# 
# 
# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go_down, showCategory = length(all_gene_symbols)) + 
#   labs(title = "(Moutsopoulos) Underenriched GO Biological Processes in the Significant DEGs (n=10)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))
# 
# 
# ora_go_up <- enrichGO(gene          = sig_entrez,
#                    OrgDb         = org.Hs.eg.db,
#                    ont           = "MF", 
#                    pAdjustMethod = "BH",
#                    pvalueCutoff  = 0.05,
#                    qvalueCutoff  = 0.05,
#                    readable      = TRUE)  # Automatically maps Entrez back to Gene Symbol for readable plots
# 
# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go_up, showCategory = length(all_gene_symbols)) + 
#   labs(title = "(Moutsopoulos) Overenriched GO Molecular Functions in the Significant DEGs (n=10)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))
# 
# ora_go_up <- enrichGO(gene          = sig_entrez,
#                    OrgDb         = org.Hs.eg.db,
#                    ont           = "CC", 
#                    pAdjustMethod = "BH",
#                    pvalueCutoff  = 0.05,
#                    qvalueCutoff  = 0.05,
#                    readable      = TRUE)  # Automatically maps Entrez back to Gene Symbol for readable plots
# 
# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go_up, showCategory = length(all_gene_symbols)) + 
#   labs(title = "(Moutsopoulos) Overenriched GO Cellular Components in the Significant DEGs (n=10)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))
# 
# 
#
#down
# 
# 
# ora_go_down <- enrichGO(gene          = sig_entrez2,
#                    OrgDb         = org.Hs.eg.db,
#                    ont           = "MF", 
#                    pAdjustMethod = "BH",
#                    pvalueCutoff  = 0.05,
#                    qvalueCutoff  = 0.05,
#                    readable      = TRUE)  # Automatically maps Entrez back to Gene Symbol for readable plots
# 
# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go_down, showCategory = length(all_gene_symbols)) + 
#   labs(title = "(Moutsopoulos) Underenriched GO Molecular Functions in the Significant DEGs (n=10)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))
# 
# ora_go_down <- enrichGO(gene          = sig_entrez2,
#                    OrgDb         = org.Hs.eg.db,
#                    ont           = "CC", 
#                    pAdjustMethod = "BH",
#                    pvalueCutoff  = 0.05,
#                    qvalueCutoff  = 0.05,
#                    readable      = TRUE)  # Automatically maps Entrez back to Gene Symbol for readable plots
# 
# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go_down, showCategory = length(all_gene_symbols)) + 
#   labs(title = "(Moutsopoulos) Underenriched GO Cellular Components in the Significant DEGs (n=10)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))


