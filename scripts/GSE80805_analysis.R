# -------------------------------------------------------------------------
#Title: Analysis of GEO SjD and nonSjD HGU219 Microarray data
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: Program that loads in human gse80805 microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations
#Input files: 

#data/raw/GSE80805_RAW (folder of sequential .cel files)

#Output files: 

#output/02_gse80805_output/gse80805_gsea_ridgeplot.pdf
#output/02_gse80805_output/gse80805_gsea_dotplot.pdf
#output/02_gse80805_output/gse80805_gsea_fullgseaplot.pdf
#output/02_gse80805_output/gse80805_fr_leadingedge_graph.pdf
#output/02_gse80805_output/gse80805_pca.pdf
#output/02_gse80805_output/gse80805_clustered_heatmap.pdf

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

#verify that the correct CEL files have been loaded in
print(basename(cel_files))

#read the files without the argument, we are relying on the option we set above instead of the function argument
raw_data <- read.celfiles(cel_files)

#the RMA command (robust-multi array average) normalizes the dataset
expression_set <- oligo::rma(raw_data)

#set the annotation to gse80805 human dataset
expression_set <- annotateEset(expression_set, hgu219.db)

#to eliminate noise in the microarray, make a cutoff before the noise threshold
#the first step is to get the row means, then perform a shorth cutoff
means_sjd <- rowMeans(exprs(expression_set))
sh_cutoff <- shorth(means_sjd)

#this histogram with abline demonstrates the cutoff in the reads
man_threshold <- sh_cutoff
hist_res <- hist(means_sjd, 100, col = "azure3", freq = FALSE,
                 main = "Histogram of the mean intensities with cutoff line",
                 border = "antiquewhite4",
                 xlab = "Mean intensities")

abline(v = man_threshold, col = "coral4", lwd = 2)

#removes all genes under the threshold from the expression set
# expression_set_filtered <- expression_set[means_sjd >=sh_cutoff,]

#THIS SHOULD BE SET TO THE LOWEST NUMBER OF SAMPLES IN A GROUP
samples_cutoff = 2

#removes genes not expressed in at least the sample cutoff # of the samples
idx_man_threshold <- apply(exprs(expression_set), 1,function(x){sum(x > man_threshold) >=samples_cutoff})
manfiltered_set <- subset(expression_set, idx_man_threshold) # filter out the probes do not meet the criteria

#get rid of unannotated transcript clusters (without a symbol) by making a subset
anno_set <- fData(manfiltered_set)
anno_set <- subset(anno_set, !is.na(SYMBOL))

#check how many rows have same probe id but mapped to dif genes
anno_grouped <- group_by(anno_set, PROBEID)

#list out all the distinct IDs and the corresponding frequency
anno_summarized <- dplyr::summarize(anno_grouped, no_of_matches = n_distinct(SYMBOL)) 

#filter for the IDs that have mapping greater than 1
anno_filtered <- filter(anno_summarized, no_of_matches > 1) 

#matching the probes that need to be removed
ids_to_exlude <- (featureNames(manfiltered_set) %in% anno_filtered$PROBEID) 

#filter out the probes having multiple mappings; and create the final ExpressionSet
anno_final <- subset(manfiltered_set, !ids_to_exlude) 

fData(anno_final)$PROBEID <- rownames(fData(anno_final))
fData(anno_final) <- left_join(fData(anno_final), anno_set)
rownames(fData(anno_final)) <- fData(anno_final)$PROBEID 

length(which(!is.na(fData(anno_final)$SYMBOL))) 

boxplot(anno_final)

#remove genes without a specific gene symbol
f_filbyNA <- na.omit(fData(anno_final)) #filter out the NA rows
ids_to_exlude_NA <- (featureNames(anno_final) %in% f_filbyNA$PROBEID) #match the feature names from ExpressionSet to the annotated probesetIDs that are left; it is a logical object
anno_final = subset(anno_final, ids_to_exlude_NA)  # subset the ExpressionSet for which includes the features that are only truly annotated

#remove aceview unclassified stuff
df_Aceview = fData(anno_final)
no_of_AceView = df_Aceview[grepl("AceView", df_Aceview$GENENAME),]

f_filbyAceView = df_Aceview[!grepl("AceView", df_Aceview$GENENAME),]
ids_to_match_AceView <- (featureNames(anno_final) %in% f_filbyAceView$PROBEID)
anno_final = subset(anno_final, ids_to_match_AceView)

df_pseudo = fData(anno_final)
no_of_pseudo = df_pseudo[grepl("pseudogene", df_pseudo$GENENAME),]

f_filbypseudogene = df_pseudo[!grepl("pseudogene", df_pseudo$GENENAME),]
ids_to_match_pseudogene <- (featureNames(anno_final) %in% f_filbypseudogene$PROBEID)
anno_final = subset(anno_final, ids_to_match_pseudogene)

#remove genes without a gene name
df_threebar = fData(anno_final)
no_of_threebar = df_threebar[grepl("---", df_threebar$GENENAME),]

f_filbythree = df_threebar[!grepl("---", df_threebar$GENENAME),]
ids_to_match_threebar <- (featureNames(anno_final) %in% f_filbythree$PROBEID)
anno_final = subset(anno_final, ids_to_match_threebar)

#collapse multiple transcript cluster identifiers into one measure for the same gene
fData = fData(anno_final)
n_occur <- data.frame(table(fData$SYMBOL))
n_occur<-n_occur[n_occur$Freq > 1,]

ids = fData(anno_final)[,c(1,3)]
ids = ids[ids[,2] != '',] 
ID2gene = ids
exprSet = exprs(anno_final) 

{
  MAX = by(exprSet, ID2gene[,2], 
           function(x) rownames(x)[ which.max(rowMeans(x))])
  MAX = as.character(MAX)    
  exprSet = exprSet[rownames(exprSet) %in% MAX,]        
}

ids_fr_mulprocolpase_probes <- (featureNames(anno_final) %in% rownames(exprSet))
anno_final = subset(anno_final, ids_fr_mulprocolpase_probes)

anno_final_gse80805 <- anno_final


# limma differential expression analysis and GSEA -------------------------

#define groups (organize in folder beforehand)
groups <- factor(c(rep("SjD", 2), rep("Non", 2)))

#set up design matrix for limma, either 0 or 1 for each group for the comparison
design <- model.matrix(~0 + groups)

#set each design matrix column to either Healthy or SjD
colnames(design) <- levels(groups)

contrast.matrix <- makeContrasts(SjDvsHealthy = SjD - Non, levels = design)

# Fit the model on the filtered dataset and contrast matrix
fit2 <- contrasts.fit(lmFit(anno_final, design), contrast.matrix)

#performs bayesian smoothing on the data
fit2 <- eBayes(fit2)

#BH FDR correction
results <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH")

hist(results$P.Value, col = brewer.pal(3, name = "Set2")[3],
     main = "SjD vs NonSjD MSG", xlab = "p-values")

gene_for_up_down_set <- bitr(unique(results$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db) 

#DEG_for_up_down_set=merge(results, gene_for_up_down_set,by.y='SYMBOL',by.x='SYMBOL') #merge symbol with entrezID

DEG_for_up_down_set <- results %>%
  filter(!is.na(ENTREZID)) %>% 
  group_by(ENTREZID) %>%
  filter(abs(t) == max(abs(t))) %>%
  dplyr::slice(1) %>%
  ungroup()

#Create the named ranked list for GSEA
ranked_genes <- DEG_for_up_down_set$t
names(ranked_genes) <- DEG_for_up_down_set$ENTREZID
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

# 3. Verify it worked by looking at the top 5 genes
head(ranked_genes, 5)

#Map to Hallmark Gene Pathways (gemini helped with this)
m_t2g <- msigdbr(species = "Homo sapiens", category = "H")[, c("gs_name", "entrez_gene")]

#Run GSEA looking for hallmark enrichment
#Apparently GSEA relies on a random seed, so for reproducibility, the seed is set
set.seed(1234)

#runs gsea with ranked gene list against hallmark human pathways
gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g)

#### End https://rpubs.com/freddymm/678706 code


# leading edge analysis part 1 --------------------------------------------

#Convert the GSEA results into a clean new data frame
gsea_res_df <- as.data.frame(gsea_res)

#Create a list where each element is the hallmark pathway name and its core enriched genes
#Performed using primarily the setNames function and the list apply function
all_leading_edges <- setNames(lapply(gsea_res_df$core_enrichment, 
                                     function(x) unlist(strsplit(x, "/"))),gsea_res_df$Description)

#Map all leading edge lists to symbols in one go
all_gene_symbols <- lapply(all_leading_edges, function(genes){
  AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = "ENTREZID")})

#Flatten the list into a single long-format data frame
final_symbol_table <- bind_rows(all_gene_symbols, .id = "Pathway")

#Count frequency across pathways
gene_freq <- sort(table(unlist(all_leading_edges)), decreasing = TRUE)

#Convert to data frame with Entrez IDs as a column
gene_freq_df <- data.frame(ENTREZID = names(gene_freq),pathway_count = as.integer(gene_freq))

# Map EntrezIDs to gene symbols using org.Hs.eg.db 
gene_freq_annotated <- AnnotationDbi::select(org.Hs.eg.db, 
                                             keys = gene_freq_df$ENTREZID, columns = c("SYMBOL", "GENENAME"), keytype = "ENTREZID")

# Merge symbol back with frequency counts
gene_freq_merged <- merge(gene_freq_df, gene_freq_annotated, by = "ENTREZID")

# Sort by pathway count so most shared genes are at top
gene_freq_merged <- gene_freq_merged[order(-gene_freq_merged$pathway_count), ]

# Iterate over EntrezID values directly, not names of the column
pathway_membership <- sapply(gene_freq_merged$ENTREZID, function(gene) {
  pathways <- names(Filter(function(x) gene %in% x, all_leading_edges))
  paste(pathways, collapse = "; ")
})

# Now assign it
gene_freq_merged$pathways <- pathway_membership


# visualizations and plots ------------------------------------------------

#visualize the hallmark enriched pathways by gene ratio using dotplot function
gse80805_gsea_dotplot <- enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in SjD (n=6) vs NonSjD (n=6) MSG RNA, arranged by Gene Ratio") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
        title = element_text(size = 9), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/02_gse80805_output/gse80805_gsea_dotplot.pdf", plot = gse80805_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)


#visualize the hallmark enriched pathways by LogFC using ridgeplot function
gse80805_gsea_ridgeplot <- ridgeplot(gsea_res) + labs(x = "LogFC", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in SjD (n=6) vs. nonSjD (n=6) MSG RNA, arranged by LogFC") + 
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), title = element_text(size = 9), plot.title.position = "plot", 
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/02_gse80805_output/gse80805_gsea_ridgeplot.pdf", plot = gse80805_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), 
                            base_size = 9, title = "Overlayed GSEA Plots of Enriched Hallmark Pathways, n=8")

#since GSEAplot2 is 3 plots stitched together, fixing the legend requires modifying
#one in particular. Theme() doesn't work on the full one
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
                                                   legend.text = element_text(size = 5))

ggsave("output/02_gse80805_output/gse80805_gsea_fullgseaplot.pdf", plot = full_gsea_plot, width = 8, height = 6, useDingbats = FALSE)


# leading edge -> plotting ------------------------------------------------

#Constructs the list of edges for the connected graph
edge_list <- gene_freq_merged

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

ggsave("output/02_gse80805_output/gse80805_fr_leadingedge_graph.pdf", plot = fr_graph, width = 8, height = 6, useDingbats = FALSE)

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
  labs(
    title = "(Moutsopoulos) Filtered PCA of Late SjD vs Early/Intermediate SjD Microarray Samples, n=10",
    x = paste0("PC1: ", round(var_explained[1]*100, 1), "% variance"),
    y = paste0("PC2: ", round(var_explained[2]*100, 1), "% variance"))

ggsave("output/02_gse80805_output/gse80805_pca.pdf", plot = pca_plot, width = 8, height = 6, useDingbats = FALSE)

# clustered heatmap with dendogram ----------------------------------------

#Calculate variance for each gene (row)
gene_variance <- apply(exprs(anno_final), 1, var)

#Select the top 1000 most variable genes (to save memory)
top_genes_heatmap <- exprs(anno_final)[order(gene_variance, decreasing = TRUE)[1:1000], ]

#Create the heatmap with this filtered, manageable dataset
gse80805heatmap <- pheatmap(top_genes_heatmap, scale = "row", clustering_method = "ward.D2", main = "(Moutsopoulos) Filtered Clustered Heatmap (Top 1000 Variable Genes)",
                         show_rownames = FALSE)

ggsave("output/02_gse80805_output/gse80805_clustered_heatmap.pdf", plot = gse80805heatmap, width = 8, height = 6, useDingbats = FALSE)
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
