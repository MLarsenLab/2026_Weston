


#Input: Three microarray datasets from different platforms that have already been normalized and prefiltered
#Function: Combine the datasets and run through covariate-corrected limma, followed by downstream analysis.
#also performs ComBat correction for certain other kinds of downstream analysis, and outputs file ready for 
#CIBERSORTx mixture upload



BiocManager::install("sva")
library(sva)


#Dependency: assumes you have processed your three datasets into these objects:
#anno_final_clariom, anno_final_hgu133, anno_final_agilent

#extract log2 expression matrices for each platform and change their rownames to symbols for sorting
expr_clariom <- exprs(anno_final_clariom)
rownames(expr_clariom) <- fData(anno_final_clariom)$SYMBOL
expr_hgu133 <- exprs(anno_final_hgu133)
rownames(expr_hgu133) <- fData(anno_final_hgu133)$SYMBOL
expr_agilent <- exprs(anno_final_agilent)
rownames(expr_agilent) <- fData(anno_final_agilent)$SYMBOL

#identify the common genes shared between them
common_genes <- intersect(intersect(rownames(expr_clariom), rownames(expr_hgu133)), rownames(expr_agilent))

#subset each platform with only intersecting genes
expr_clariom_intersect <- expr_clariom[common_genes, ]
expr_hgu133_intersect <- expr_hgu133[common_genes, ]
expr_agilent_intersect <- expr_agilent[common_genes, ]

#merge the datasets. They are all in the right order because of the common genes intersect function
expr_combined <- cbind(expr_clariom_intersect, expr_hgu133_intersect, expr_agilent_intersect)

#define the batches for comBat and limma covariate correction
batch <- c(rep("ClariomD", ncol(expr_clariom_sub)),
           rep("HGU133", ncol(expr_hgu133_sub)),
           rep("Agilent", ncol(expr_agilent_sub)))

#set the condition for the subgroups. Hardcoded to the number of samples I'm currently working with
#the ordering of the vector simply follows the order of the merged matrix
condition <- c(rep("nonSjD", 6), 
               rep("EarlyInter", 6), 
               rep("nonSjD", 5), 
               rep("EarlyInter", 7),
               rep("Late", 3),
               rep("EarlyInter", 7), 
               rep("Late", 1),
               rep("nonSjD", 6))

#for full scale analysis, the conditions remain the same other than merging the SjD subgroups
broader_condition <- c(rep("nonSjD", 6), 
                       rep("SjD", 6), 
                       rep("nonSjD", 5), 
                       rep("SjD", 7),
                       rep("SjD", 3),
                       rep("SjD", 7), 
                       rep("SjD", 1),
                       rep("nonSjD", 6))

#turn the group vectors into factor with levels for use in the model matrix
groups <- factor(condition, levels = c("nonSjD", "EarlyInter", "Late"))
broader_groups <- factor(broader_condition, levels = c("nonSjD", "SjD"))

#set the platform to the batch, same for both comparisons
platform <- factor(batch)

#set up design matrix for limma, either 0 or 1 for each group for the comparison
#also include the platform as a covariate
design <- model.matrix(~0 + groups + platform)
broader_design <- model.matrix(~0 + broader_groups + platform)

#set each design matrix column
colnames(design)[1:3] <- c("nonSjD", "EarlyInter", "Late")
colnames(broader_design)[1:2] <- c("nonSjD", "SjD")

#set up the contrast matrix to compare the groups
contrast.matrix <- makeContrasts(EarlyInter_vs_nonSjD = EarlyInter - nonSjD,  
                                 Late_vs_EarlyInter = Late - EarlyInter,       
                                 Late_vs_nonSjD = Late - nonSjD,   
                                 levels = design)

broader_contrast.matrix <- makeContrasts(SjD_vs_nonSjD = SjD - nonSjD,
                                         levels = broader_design)

#fit the linear model to the data 
datafit <- eBayes(contrasts.fit((lmFit(expr_combined, design)), contrast.matrix))
broader_datafit <- eBayes(contrasts.fit((lmFit(expr_combined, broader_design)), broader_contrast.matrix))

#generate differential expression results tables for each pairwise comparison
#onset, or the initial stages of the disease
results_onset <- topTable(datafit, coef = "EarlyInter_vs_nonSjD", number = Inf, adjust.method = "BH")

#progression, or the later stages of the disease
results_progression <- topTable(datafit, coef = "Late_vs_EarlyInter", number = Inf, adjust.method = "BH")

#drastic (not particularly helpful), or no disease vs late disease
results_drastic <- topTable(datafit, coef = "Late_vs_nonSjD", number = Inf, adjust.method = "BH")

#broad, or the more general SjD vs nonSjD comparison
results_broad <- topTable(broader_datafit, coef = "SjD_vs_nonSjD", number = Inf, adjust.method = "BH")

#This is a diagnostic check to see if the null hypothesis are uniformly distributed

#here, you can adjust what result set the downstream analysis will act upon
hist(results_progression$P.Value, col = brewer.pal(3, name = "Set2")[3],
     main = "SjD vs NonSjD MSG", xlab = "p-values")



#make a symbol column for the results
results_progression$SYMBOL <- rownames(results_progression)
gene_for_up_down_set <- bitr(unique(results_progression$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db) 
DEG_for_up_down_set=merge(results_progression, gene_for_up_down_set,by.y='SYMBOL',by.x='SYMBOL') #merge symbol with entrezID


#create a ranked list for the GSEA
DEG_for_up_down_set <- DEG_for_up_down_set %>% group_by(ENTREZID) %>% filter(abs(t) == max(abs(t))) %>%dplyr::slice(1) %>%
  ungroup()
ranked_genes <- DEG_for_up_down_set$t

#change the names to entrez id for GSEA
names(ranked_genes) <- DEG_for_up_down_set$ENTREZID

#sort the genes
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

#load in the hallmark database
m_t2g <- msigdbr(species = "Homo sapiens", category = "H")[, c("gs_name", "entrez_gene")]

#GSEA relies on a random seed, so for reproducibility, the seed is set
set.seed(1234)

#runs gsea with ranked gene list against hallmark human pathways
gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g)


# load in the GO Biological Process (GO:BP) database from MSigDB
m_t2g_go_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")[, c("gs_name", "entrez_gene")]

# GSEA relies on a random seed, so for reproducibility, the seed is set
set.seed(1234)

# runs gsea with ranked gene list against GO BP human pathways
gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g_go_bp)


#Description: Visualizations of hallmark enriched pathways

#visualize the hallmark enriched pathways by gene ratio using dotplot function
enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in Late vs. Early/Intermediate SjD MSG RNA, Merged Batch Covariate") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
        title = element_text(size = 9), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
ridgeplot(gsea_res) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in Late vs. Early/Intermediate SjD MSG RNA, Merged Batch Covariate") + 
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
        title = element_text(size = 9), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

# #visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
# full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), 
#                             base_size = 9, title = "Overlayed GSEA Plots of Enriched Hallmark Pathways")
# 
# #since GSEAplot2 is 3 plots stitched together, fixing the legend requires modifying
# #one in particular. Theme() doesn't work on the full one
# full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
#                                                    legend.text = element_text(size = 5))

print(full_gsea_plot)

#
#
#
#






mod <- model.matrix(~as.factor(condition))

# Run PCA on the uncorrected data
pca_before <- prcomp(t(expr_combined), scale. = TRUE)

pca_data_before <- data.frame(
  Sample = rownames(pca_before$x),
  PC1 = pca_before$x[, 1],
  PC2 = pca_before$x[, 2],
  Platform = batch,      
  Condition = condition   
)
ggplot(pca_data_before, aes(x = PC1, y = PC2, color = Platform, shape = Condition)) + geom_point(size = 3) +
  theme_minimal() + labs(title = "PCA before ComBat correction",
                         x = paste0("PC1: ", round(percent_var[1]*100, 1), "% variance"),
                         y = paste0("PC2: ", round(percent_var[2]*100, 1), "% variance"))

expr_batchcorrected <- ComBat(dat = expr_combined, 
                              batch = batch, 
                              mod = mod, 
                              par.prior = TRUE)

# Run PCA on the corrected
pca_after <- prcomp(t(expr_batchcorrected), scale. = TRUE)

pca_data_after <- data.frame(
  Sample = rownames(pca_after$x),
  PC1 = pca_after$x[, 1],
  PC2 = pca_after$x[, 2],
  Platform = batch,      
  Condition = condition   
)
ggplot(pca_data_after, aes(x = PC1, y = PC2, color = Platform, shape = Condition)) + geom_point(size = 3) +
  theme_minimal() + labs(title = "PCA after ComBat correction",
                         x = paste0("PC1: ", round(percent_var[1]*100, 1), "% variance"),
                         y = paste0("PC2: ", round(percent_var[2]*100, 1), "% variance"))




#Description: This code generates a clustered heatmap with 2 dimensional overlapped dendogram

#Calculate variance for each gene (row)
gene_variance <- apply(expr_batchcorrected, 1, var)

#Select the top 1000 most variable genes (to save memory)
top_genes_heatmap <- expr_batchcorrected[order(gene_variance, decreasing = TRUE)[1:1000], ]

abbrevnames <- rownames(top_genes_heatmap)

abbrevnames_df <- as.data.frame(abbrevnames)

#Create the heatmap with this filtered, manageable dataset
pheatmap(top_genes_heatmap, scale = "row", clustering_method = "ward.D2", main = "Clustered ComBat Heatmap, Top 1000 Variable Genes",
         show_rownames = FALSE, annotation_col = data.frame(Condition = condition, row.names = colnames(top_genes_heatmap)))




sorted_by_fc <- results_progression[order(results_progression$logFC), ]

# Filter your limma results for significant genes (e.g., FDR < 0.05)
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

# Select the top 100 (or however many you want) significant genes sorted by p-value
top_deg_symbols <- rownames(significant_results)[1:20]

# Subset the batch-corrected expression matrix using these DEGs
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_nohealth <- top_genes_heatmap[, condition != "nonSjD"]

condition_nohealth <- condition[!condition %in% c("nonSjD")]

sortedtopheatmap <- top_genes_heatmap_nohealth[, order(condition_nohealth == "Late")]

# Create the heatmap
pheatmap(sortedtopheatmap, 
         scale = "row", 
         clustering_method = "ward.D2", 
         cluster_cols = FALSE,
         cluster_rows = TRUE,
         main = "Heatmap of Top DN 20 DEGs (Late vs Early/Intermediate)",
         show_rownames = TRUE,
         annotation_col = data.frame(Condition = condition_nohealth, row.names = colnames(top_genes_heatmap_nohealth)))


sorted_by_fc <- results_progression[order(results_progression$logFC), ]

# Filter your limma results for significant genes (e.g., FDR < 0.05)
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)
#Performs ORA
sig_up = subset(significant_results, logFC < 0)
#Extract and map the unique Entrez IDs for the significant genes
sig_entrez_up <- bitr(unique(rownames(sig_up)), 
                      fromType = "SYMBOL", 
                      toType = "ENTREZID", 
                      OrgDb = org.Hs.eg.db)$ENTREZID

#perform ora using BP (biological process)
ora_go <- enrichGO(gene          = sig_entrez_up,
                   OrgDb         = org.Hs.eg.db,
                   ont           = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.05,
                   readable      = TRUE)
# Visualize GO ORA with a Dotplot
# Visualize GO ORA with a Dotplot

ora_go_simplified <- clusterProfiler::simplify(ora_go, cutoff=0.7, by="p.adjust", select_fun=min)

enrichplot::dotplot(ora_go_simplified, showCategory = 15) + 
  labs(title = "ORA of GO Biological Processes (p.adjust < 0.05, logFC < 0)") +
  theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold"),
        axis.text.y = element_text(size = 10))




#Currently not using this code, but it finds the leading edge genes within the pathways
#I found it kind of hard to interpret
#Convert the GSEA results into a clean new data frame
gsea_res_df <- as.data.frame(gsea_res)

#Create a list where each element is the hallmark pathway name and its core enriched genes
#Performed using primarily the setNames function and the list apply function
all_leading_edges <- setNames(lapply(gsea_res_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_df$Description)

#Map all leading edge lists to symbols in one go
all_gene_symbols <- lapply(all_leading_edges, function(genes){AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = "ENTREZID")})

#Flatten the list into a single long-format data frame
final_symbol_table <- bind_rows(all_gene_symbols, .id = "Pathway")

#Count frequency across pathways
gene_freq <- sort(table(unlist(all_leading_edges)), decreasing = TRUE)

#Convert to data frame with Entrez IDs as a column
gene_freq_df <- data.frame(ENTREZID = names(gene_freq),pathway_count = as.integer(gene_freq))

# Map EntrezIDs to gene symbols using org.Hs.eg.db 
gene_freq_annotated <- AnnotationDbi::select(org.Hs.eg.db, keys = gene_freq_df$ENTREZID, columns = c("SYMBOL", "GENENAME"), keytype = "ENTREZID")

# Merge symbol back with frequency counts
gene_freq_merged <- merge(gene_freq_df, gene_freq_annotated, by = "ENTREZID")

# Sort by pathway count so most shared genes are at top
gene_freq_merged <- gene_freq_merged[order(-gene_freq_merged$pathway_count), ]

# Iterate over EntrezID values directly, not names of the column
pathway_membership <- sapply(gene_freq_merged$ENTREZID, function(gene) {pathways <- names(Filter(function(x) gene %in% x, all_leading_edges))
paste(pathways, collapse = "; ")
})

# Now assign it
gene_freq_merged$pathways <- pathway_membership

#Constructs the list of edges for the connected graph
edge_list <- gene_freq_merged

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
#This allows us to color and size them differently in the plot (AI, don't know this package well)
V(cnet_graph_obj)$type <- ifelse(V(cnet_graph_obj)$name %in% edge_list$from, "Pathway", "Gene")

#Fruchterman-Reingold (fr)
ggraph(cnet_graph_obj, layout = "fr") + geom_edge_link(alpha = 0.4, color = "gray50") +
  geom_node_point(aes(color = type, size = type)) +
  geom_node_text(aes(label = name), repel = TRUE, box.padding = 0.5, size = 2, max.overlaps = 15) +
  scale_color_manual(values = c("Pathway" = "#B8860B", "Gene" = "#808080")) +
  scale_size_manual(values = c("Pathway" = 5, "Gene" = 3)) +
  theme_void() +
  labs(title = "Gene-Pathway Concept Network (cnet) for GSEA Leading Edge, n=12",
       subtitle = "Core-enriched genes associated with 4 or more hallmark pathways",
       color = "Node Type",
       size = "Node Type")


















