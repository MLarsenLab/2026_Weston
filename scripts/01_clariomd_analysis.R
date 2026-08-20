# -------------------------------------------------------------------------
#Title: Analysis of SjD and nonSjD ClariomD Microarray data
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/21/26
#R version: 4.5.1
#Description: Program that loads in human clariomd microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations

#Resources consulted for drafting, testing, and debugging:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706, https://pubmed.ncbi.nlm.nih.gov/36033512/
#Gemini 3.1 Pro, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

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

#save for downstream analysis
anno_final_clariom <- anno_final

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

#We don't care too much about the following code, more for reference

# Limma differential expression analysis ------------------------------------------------------------------

groups <- factor(c(rep("Healthy", 6), rep("SjD", 6)))
design <- model.matrix(~0 + groups)
colnames(design) <- levels(groups)
contrast.matrix <- makeContrasts(SjDvsHealthy = SjD - Healthy, levels = design)

#fit the linear model to the data
datafit <- contrasts.fit(lmFit(anno_final, design), contrast.matrix)
datafit <- eBayes(datafit)
results <- topTable(datafit, coef = 1, number = Inf, adjust.method = "BH")

# Run GSEA ----------------------------------------------------------------

#created list of genes sorted by t stat
ranked_genes <- setNames(results$t, results$SYMBOL)
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

#set seed and database
set.seed(1234)
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

#run gsea
gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g, pAdjustMethod = "BH", eps = 0)

# Leading edge analysis part 1 --------------------------------------------

leading_edges <- setNames(lapply(gsea_res_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_df$Description)
gene_freq <- sort(table(unlist(leading_edges)), decreasing = TRUE)
gene_freq_df <- data.frame(SYMBOL = names(gene_freq), pathway_count = as.integer(gene_freq), stringsAsFactors = FALSE)
gene_freq_df$pathways <- sapply(gene_freq_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges))
paste(pathways, collapse = "; ")})

# Plots and visualizations of GSEA ----------------------------------------

#visualize the hallmark enriched pathways by gene ratio using dotplot function
clariomd_gsea_dotplot <- enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/01_clariomd_output/clariomd_gsea_dotplot.pdf", plot = clariomd_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
clariomd_gsea_ridgeplot <- ridgeplot(gsea_res) + labs(x = "LogFC", y = "Hallmark Gene Sets") + 
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/01_clariomd_output/clariomd_gsea_ridgeplot.pdf", plot = clariomd_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), base_size = 9)
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
                                                   legend.text = element_text(size = 5))
ggsave("output/01_clariomd_output/clariomd_gsea_fullgseaplot.pdf", plot = full_gsea_plot, width = 8, height = 6, useDingbats = FALSE)

# Leading edge -> plotting ---------------------------------------------------

#Constructs the list of edges for the connected graph
edge_list <- gene_freq_df

#Filter for genes that are included in 4 or more hallmark pathways
edge_list <- filter(edge_list, pathway_count >= 4)

#Keep only the columns needed for the network
edge_list <- dplyr::select(edge_list, SYMBOL, pathways)

#Split the semicolon-separated pathways into multiple rows
edge_list <- separate_rows(edge_list, pathways, sep = ";\\s*")

#Format as an edge list connecting genes to pathways
edge_list <- dplyr::select(edge_list, from = pathways, to = SYMBOL)

#Create an igraph object from the edge list
cnet_graph_obj <- graph_from_data_frame(edge_list, directed = FALSE)

#Add a node attribute to distinguish between Pathways and Genes
#This allows us to color and size them differently in the plot
V(cnet_graph_obj)$type <- ifelse(V(cnet_graph_obj)$name %in% edge_list$from, "Pathway", "Gene")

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

ggsave("output/01_clariomd_output/clariomd_fr_leadingedge_graph.pdf", plot = fr_graph, width = 8, height = 6, useDingbats = FALSE)

sample_names_clean1 <- c("ClariomD_Healthy1", "ClariomD_Healthy2", "ClariomD_Healthy3", "ClariomD_Healthy4",
                         "ClariomD_Healthy5", "ClariomD_Healthy6", "ClariomD_SjD1", "ClariomD_SjD2", 
                         "ClariomD_SjD3", "ClariomD_SjD4", "ClariomD_SjD5", "ClariomD_SjD6")
colnames(expression_set) <- sample_names_clean1


# Principle component analysis --------------------------------------------

#Extract expression values from your expression_set
#Transpose the matrix so the rows and columns are flipped (samples = rows, genes = columns)
pca_data <- t(exprs(anno_final))

pca_res <- prcomp(pca_data, center = TRUE, scale. = TRUE)

#Calculate percentage of variance for each component
percent_var <- pca_res$sdev^2 / sum(pca_res$sdev^2)

#Create a dataframe for plotting
pca_df <- data.frame(PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], Group = groups) 
pca_df$sample_names <- basename(sample_names_clean1)

#generate PCA plot of samples
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) + geom_point(size = 3) +
  geom_text_repel(aes(label = sample_names), size = 3, max.overlaps = Inf) +
  theme_minimal() + labs(title = "Filtered PCA of SjD vs NonSjD Microarray Samples, n=12",
                         x = paste0("PC1: ", round(percent_var[1]*100, 1), "% variance"),
                         y = paste0("PC2: ", round(percent_var[2]*100, 1), "% variance"))

ggsave("output/01_clariomd_output/clariomd_pca.pdf", plot = pca_plot, width = 8, height = 6, useDingbats = FALSE)

# Clustered heatmap with dendogram ----------------------------------------

#Calculate variance for each gene (row)
gene_variance <- apply(exprs(anno_final), 1, var)

#Select the top 1000 most variable genes (to save memory)
top_genes_heatmap <- exprs(anno_final)[order(gene_variance, decreasing = TRUE)[1:1000], ]

#Create the heatmap with this filtered, manageable dataset
clariomheatmap <- pheatmap(top_genes_heatmap, scale = "row", clustering_method = "ward.D2", main = "Filtered Clustered Heatmap (Top 1000 Variable Genes)",
                           show_rownames = FALSE)

ggsave("output/01_clariomd_output/clariomd_clustered_heatmap.pdf", plot = clariomheatmap, width = 8, height = 6, useDingbats = FALSE)


# Overrepresentation analysis ---------------------------------------------

#generate a dataframe of significant genes of interest based on p value and log fold change
#Reusing DEG_for_up_down_set which already contains ENTREZIDs mapped in the step above
sig_genes <- DEG_for_up_down_set %>%
  filter(P.Value < 0.1 & abs(logFC) > 1)

#Extract unique Entrez IDs directly without re-running bitr()
sig_entrez <- unique(sig_genes$ENTREZID)

#perform ora using BP (biological process)
ora_go <- enrichGO(gene          = sig_entrez,
                   OrgDb         = org.Hs.eg.db,
                   ont           = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.05,
                   readable      = TRUE)



# old code ----------------------------------------------------------------

# # Save required output expression matrix for downstream scripts
# expr_clariom <- exprs(anno_final)
# 
# #make a subset of entries with symbols 
# anno_set <- subset(anno_set, !is.na(SYMBOL))
# 
# ###Collapse identical probes that map to different genes
# 
# #group the filtered dataframe by probeid
# anno_grouped <- group_by(anno_set, PROBEID) 
# 
# #list out all the distinct IDs and the corresponding frequency
# anno_summarized <- dplyr::summarize(anno_grouped, no_of_matches = n_distinct(SYMBOL)) 
# 
# #filter for the IDs that map to more than one target
# anno_filtered <- filter(anno_summarized, no_of_matches > 1) 
# 
# #matching the probes that need to be removed
# ids_to_exclude <- (featureNames(expression_set) %in% anno_filtered$PROBEID) 
# 
# #filter out the probes having multiple mappings; and create the final ExpressionSet
# anno_final <- subset(expression_set, !ids_to_exclude) 
# 
# #since we just performed a dplyr filtering, we need to now fix the structure of the set
# 
# #change the probeIDs to what the rownames are
# fData(anno_final)$PROBEID <- rownames(fData(anno_final))
# 
# #join together the annotations with the filtered annotated set
# fData(anno_final) <- left_join(fData(anno_final), anno_set)
# 
# #returns the probeIDs to the rownames so bioconductor doesn't get mad
# rownames(fData(anno_final)) <- fData(anno_final)$PROBEID 
# 
# #data should be distributed roughly as normal 
# boxplot(anno_final)
# 
# ###remove genes that we can't interpret
# 
# #remove Aceview uncharacterized transcripts
# #make a clean dataframe
# df_Aceview = fData(anno_final)
# 
# #searches the gene name column for the characters "AceView"
# no_of_AceView = df_Aceview[grepl("AceView", df_Aceview$GENENAME),]
# 
# #does the opposite, makes frame with only non Aceview
# f_filbyAceView = df_Aceview[!grepl("AceView", df_Aceview$GENENAME),]
# 
# #Makes a guide that includes a true/false depending if it is in the filtered AceView dataframe
# ids_to_match_AceView <- (featureNames(anno_final) %in% f_filbyAceView$PROBEID)
# 
# #Subsets the annotated final expression set
# anno_final = subset(anno_final, ids_to_match_AceView)
# 
# #remove pseudogenes by the same logic as AceView
# df_pseudo = fData(anno_final)
# no_of_pseudo = df_pseudo[grepl("pseudogene", df_pseudo$GENENAME),]
# f_filbypseudogene = df_pseudo[!grepl("pseudogene", df_pseudo$GENENAME),]
# ids_to_match_pseudogene <- (featureNames(anno_final) %in% f_filbypseudogene$PROBEID)
# anno_final = subset(anno_final, ids_to_match_pseudogene)
# 
# #remove genes without gene name by the same logic as AceView
# df_threebar = fData(anno_final)
# no_of_threebar = df_threebar[grepl("---", df_threebar$GENENAME),]
# f_filbythree = df_threebar[!grepl("---", df_threebar$GENENAME),]
# ids_to_match_threebar <- (featureNames(anno_final) %in% f_filbythree$PROBEID)
# anno_final = subset(anno_final, ids_to_match_threebar)
# 
# #collapse multiple transcript cluster identifiers into one measure for the same gene
# fData = fData(anno_final)
# n_occur <- data.frame(table(fData$SYMBOL))
# n_occur<-n_occur[n_occur$Freq > 1,]
# 
# ids = fData(anno_final)[,c(1,3)]  ## only need the probesetIDs (1st column) and gene symbols (3rd column)
# ids = ids[ids[,2] != '',]  ## get rid of 'NA' gene symbols 
# ID2gene = ids
# exprSet = exprs(anno_final) 
# 
# {
#   MAX = by(exprSet, ID2gene[,2], 
#            function(x) rownames(x)[ which.max(rowMeans(x))])
#   MAX = as.character(MAX)    
#   exprSet = exprSet[rownames(exprSet) %in% MAX,]        
# }
# 
# ids_fr_mulprocolpase_probes <- (featureNames(anno_final) %in% rownames(exprSet))
# anno_final = subset(anno_final, ids_fr_mulprocolpase_probes)
