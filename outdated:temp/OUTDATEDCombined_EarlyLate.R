BiocManager::install("sva")
library(sva)
#Step 1: integrate the 

# Assuming you have processed your three datasets into these objects:
# anno_final_clariom, anno_final_hgu133, anno_final_agilent

# Extract log2 expression matrices
expr_clariom <- exprs(anno_final_clariom)
rownames(expr_clariom) <- fData(anno_final_clariom)$SYMBOL

expr_hgu133 <- exprs(anno_final_hgu133)
rownames(expr_hgu133) <- fData(anno_final_hgu133)$SYMBOL

expr_agilent <- exprs(anno_final_agilent)
rownames(expr_agilent) <- fData(anno_final_agilent)$SYMBOL

# Find the common gene symbols
common_genes <- intersect(intersect(rownames(expr_clariom), rownames(expr_hgu133)), rownames(expr_agilent))

expr_clariom_sub <- expr_clariom[common_genes, ]
expr_hgu133_sub <- expr_hgu133[common_genes, ]
expr_agilent_sub <- expr_agilent[common_genes, ]

expr_combined <- cbind(expr_clariom_sub, expr_hgu133_sub, expr_agilent_sub)

new_expr_combined <- expr_combined[, -c(1:6)]
new_expr_combined <- new_expr_combined[, -c(7:11)]
new_expr_combined <- new_expr_combined[, -c(25:30)]

batch <- c(rep("ClariomD", 6),
           rep("HGU133", 10),
           rep("Agilent", 8))

condition <- c(rep("Earlyinter", 13), 
               rep("Late", 3), 
               rep("Earlyinter", 7), 
               rep("Late", 1))

mod <- model.matrix(~as.factor(condition))

# Run PCA on the uncorrected data
pca_before <- prcomp(t(new_expr_combined), scale. = TRUE)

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

expr_batchcorrected <- ComBat(dat = new_expr_combined, 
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

#define groups (organize in folder beforehand)
groups <- factor(condition, levels = c("Earlyinter", "Late"))

platform <- factor(batch)


#set up design matrix for limma, either 0 or 1 for each group for the comparison
#also include the platform as a covariate
design <- model.matrix(~0 + groups + platform)

#set each design matrix column to either Healthy or SjD
colnames(design)[1:2] <- c("Earlyinter", "Late")

#set up the contrast matrix to compare the groups
contrast.matrix <- makeContrasts(LatevsEarlyinter = Late - Earlyinter, levels = design)

#fit the linear model to the data (UNCORRECTED BATCH)
datafit <- lmFit(new_expr_combined, design)
datafit <- contrasts.fit(datafit, contrast.matrix)

#performs bayesian smoothing on the data
datafit <- eBayes(datafit)
#BH FDR correction to account for the number of comparisons
results <- topTable(datafit, coef = 1, number = Inf, adjust.method = "BH")


#This is a diagnostic check to see if the null hypothesis are uniformly distributed
hist(results$P.Value, col = brewer.pal(3, name = "Set2")[3],
     main = "SjD vs NonSjD MSG", xlab = "p-values")

results$SYMBOL <- rownames(results)

gene_for_up_down_set <- bitr(unique(results$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db) 

DEG_for_up_down_set=merge(results, gene_for_up_down_set,by.y='SYMBOL',by.x='SYMBOL') #merge symbol with entrezID

# Create ranked list (gemini helped adapt this to my data)
DEG_for_up_down_set <- DEG_for_up_down_set %>%
  group_by(ENTREZID) %>%
  filter(abs(t) == max(abs(t))) %>%
  dplyr::slice(1) %>%
  ungroup()

ranked_genes <- DEG_for_up_down_set$t
names(ranked_genes) <- DEG_for_up_down_set$ENTREZID
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

#Map to Hallmark Gene Pathways (gemini helped with this)
m_t2g <- msigdbr(species = "Homo sapiens", category = "H")[, c("gs_name", "entrez_gene")]

#Run GSEA looking for hallmark enrichment
#Apparently GSEA relies on a random seed, so for reproducibility, the seed is set
set.seed(1234)

#runs gsea with ranked gene list against hallmark human pathways
gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g)

#### End https://rpubs.com/freddymm/678706 code

#
#
#

#Description: Leading edge analysis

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

#
#
#
#

#Description: Visualizations of hallmark enriched pathways

#visualize the hallmark enriched pathways by gene ratio using dotplot function
enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in Late (n=4) vs EarlyInter (n=20) MSG RNA, arranged by Gene Ratio") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
        title = element_text(size = 9), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
ridgeplot(gsea_res) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in  Late (n=4) vs EarlyInter (n=20) MSG RNA, arranged by LogFC") + 
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
        title = element_text(size = 9), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), 
                            base_size = 9, title = "Overlayed GSEA Plots of Enriched Hallmark Pathways, n=24")

#since GSEAplot2 is 3 plots stitched together, fixing the legend requires modifying
#one in particular. Theme() doesn't work on the full one
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
                                                   legend.text = element_text(size = 5))

print(full_gsea_plot)

#
#
#
#

#Description: Visualizes Leading Edge Analysis by CNET, AI was implemented to optimize the plot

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
  labs(title = "Gene-Pathway Concept Network (cnet) for GSEA Leading Edge, n=24",
       subtitle = "Core-enriched genes associated with 4 or more hallmark pathways",
       color = "Node Type",
       size = "Node Type")


#Description: This code generates a clustered heatmap with 2 dimensional overlapped dendogram

#Calculate variance for each gene (row)
gene_variance <- apply(expr_batchcorrected, 1, var)

#Select the top 1000 most variable genes (to save memory)
top_genes_heatmap <- expr_batchcorrected[order(gene_variance, decreasing = TRUE)[1:1000], ]

abbrevnames <- rownames(top_genes_heatmap)

abbrevnames_df <- as.data.frame(abbrevnames)

#Create the heatmap with this filtered, manageable dataset
pheatmap(top_genes_heatmap, scale = "row", clustering_method = "ward.D2", main = "Filtered Clustered Heatmap (Top 1000 Variable Genes)",
         show_rownames = FALSE, annotation_col = data.frame(Condition = condition, row.names = colnames(top_genes_heatmap)))

sorted_by_fc <- results[order(-results$logFC), ]

# Filter your limma results for significant genes (e.g., FDR < 0.05)
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

# Select the top 100 (or however many you want) significant genes sorted by p-value
top_deg_symbols <- rownames(significant_results)[1:20]

# Subset the batch-corrected expression matrix using these DEGs
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

# Create the heatmap
pheatmap(top_genes_heatmap, 
         scale = "row", 
         clustering_method = "ward.D2", 
         main = "Heatmap of Top 20 DEGs (Late vs Early/Intermediate SjD, pooled trials)",
         show_rownames = TRUE,
         annotation_col = data.frame(Condition = condition, row.names = colnames(top_genes_heatmap)))



#Performs ORA
sig_up = subset(significant_results, logFC > 0)

#Extract and map the unique Entrez IDs for the significant genes
sig_entrez_up <- bitr(unique(sig_up$SYMBOL), 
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
enrichplot::dotplot(ora_go, showCategory = 10) + 
  labs(title = "ORA of UP GO Biological Processes in Late vs Early/Intermediate (Significant DEGs)") +
  theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        axis.text.y = element_text(size = 8))










#Create the matrix and replace probe IDs with Gene Symbols
cibersort_matrix <- expr_batchcorrected
cibersort_linear <- 2^cibersort_matrix
clean_symbols <- rownames(cibersort_linear)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear) <- clean_symbols

write.table(cibersort_linear, file = "biggiemix.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)                          


expr_healthy <- expr_batchcorrected[, condition == "Healthy", drop = FALSE]
cibersort_matrix_healthy <- expr_healthy
cibersort_linear_healthy <- 2^cibersort_matrix_healthy
clean_symbols <- rownames(cibersort_linear_healthy)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear_healthy) <- clean_symbols

write.table(cibersort_linear_healthy, file = "healthyintegratedmixture.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)                          


expr_sjd <- expr_batchcorrected[, condition == "SjD", drop = FALSE]
cibersort_matrix_sjd <- expr_sjd
cibersort_linear_sjd <- 2^cibersort_matrix_sjd
clean_symbols <- rownames(cibersort_linear_sjd)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear_sjd) <- clean_symbols

write.table(cibersort_linear_sjd, file = "sjdintegratedmixture.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)   