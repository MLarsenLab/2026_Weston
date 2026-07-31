# -------------------------------------------------------------------------
#Title: Analysis of GEO SjD and nonSjD HGU133 Microarray data
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: Program that loads in human clariomd microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations
#Input files: 
#data/raw/hgu_data (folder of sequential .cel files)
#Output files: 

#output/03_agilent_output/agilent_gsea_ridgeplot.pdf
#output/03_agilent_output/agilent_gsea_dotplot.pdf
#output/03_agilent_output/agilent_gsea_fullgseaplot.pdf
#output/03_agilent_output/agilent_fr_leadingedge_graph.pdf
#output/03_agilent_output/agilent_pca.pdf
#output/03_agilent_output/agilent_clustered_heatmap.pdf

#Resources consulted:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706
#Gemini 3.1, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html were employed in 
#helping draft, test, and debug this program. 

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included



# load in and clean data --------------------------------------------------

source("scripts/00_libraries.R")

#Download the supplementary files from the GEO database into a folder (tar files)
getGEOSuppFiles("GSE127952")

#Extract the txt files from the tar format and place them into a new folder
untar("GSE127952/GSE127952_RAW.tar", exdir = "GSE127952/raw_data")

#List files
all_files <- list.files("GSE127952/raw_data", pattern = "\\.txt(\\.gz)?$", full.names = TRUE)

#Remove the GPL platform file so that we are only left with sample files
sample_files <- all_files[!gregexpr("GPL|Platform", all_files, ignore.case = TRUE) > 0]

#Green only true since the array is single color, read them into limma
raw_data <- read.maimages(sample_files, source = "agilent", green.only = TRUE)

#Background correct for negative expression values and stabilizes the variance at low intensities
bg_corrected <- limma::backgroundCorrect(raw_data, method = "normexp")

#Normalize the samples between arrays
normalized_data <- normalizeBetweenArrays(bg_corrected, method = "quantile")

#Verify that the normalization worked, boxes should be uniform
boxplot(normalized_data$E, 
        main = "Properly Normalized Agilent Data", 
        ylab = "Expression (log2)", 
        las = 2, 
        outline = FALSE)

#Turn the rownames of the normalized datta into probenames
rownames(normalized_data$E) <- normalized_data$genes$ProbeName

#use the geGEO tool to go download the data as a matrix
gse <- getGEO("GSE127952", GSEMatrix = TRUE)

#build an expression set from the data
expression_set <- gse[[1]]

#build a new matrix using your normalized data
new_expr_matrix <- normalized_data$E

#fix the naming convention
cleaned_names <- stringr::str_extract(colnames(new_expr_matrix), "GSM\\d+")

if (all(is.na(cleaned_names))) {
  stop("Filenames do not contain GSM numbers! Map them using pData(expression_set) instead.")
}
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

# Subset both
new_expr_matrix <- new_expr_matrix[common_probes, ]
expression_set <- expression_set[common_probes, ]

# Inject matrix back into ExpressionSet
exprs(expression_set) <- new_expr_matrix

# Verify work
head(exprs(expression_set))

#Fetches the platform annotation data
gpl <- getGEO("GPL20995") 
data <- Table(gpl)

# Extract the probe IDs from the expression matrix
probe_ids <- rownames(exprs(expression_set))

# Align the rows of the annotation data to the expression matrix
matched_indices <- match(probe_ids, data$ID)
aligned_annotation <- data[matched_indices, ]

# Rename columns so downstream dplyr code works automatically
colnames(aligned_annotation)[colnames(aligned_annotation) == "GENE_NAME"] <- "SYMBOL"
colnames(aligned_annotation)[colnames(aligned_annotation) == "ID"] <- "PROBEID"

# Inject the aligned annotation into the ExpressionSet
rownames(aligned_annotation) <- probe_ids
fData(expression_set) <- aligned_annotation


####Begin preprocessing filtering step

#to eliminate noise in the microarray, make a cutoff before the noise threshold
#the first step is to get the row means, then perform a shorth cutoff
means_sjd <- rowMeans(exprs(expression_set))
sh_cutoff <- shorth(means_sjd) #https://support.bioconductor.org/p/69467/#69744); shorth cutoff: 2.089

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
samples_cutoff = 6

#removes genes not expressed in at least the sample cutoff # of the samples
idx_man_threshold <- apply(exprs(expression_set), 1,function(x){sum(x > man_threshold) >=samples_cutoff})
manfiltered_set <- subset(expression_set, idx_man_threshold) # filter out the probes do not meet the criteria

#get rid of unannotated transcript clusters (without a symbol) by making a subset
anno_set <- fData(manfiltered_set)
anno_set <- subset(anno_set, !is.na(SYMBOL))

#check how many rows have same probe id but mapped to dif genes
anno_grouped <- group_by(anno_set, PROBEID) #group by the probesetIDs 

#list out all the distinct IDs and the corresponding frequency
anno_summarized <- dplyr::summarize(anno_grouped, no_of_matches = n_distinct(SYMBOL)) 

#filter for the IDs that have mapping greater than 1
anno_filtered <- filter(anno_summarized, no_of_matches > 1) 

#matching the probes that need to be removed
ids_to_exlude <- (featureNames(manfiltered_set) %in% anno_filtered$PROBEID) 

#filter out the probes having multiple mappings; and creaet the final ExpressionSet
anno_final <- subset(manfiltered_set, !ids_to_exlude) 

anno_final_agilent <- anno_final

fData(anno_final)$PROBEID <- rownames(fData(anno_final))
fData(anno_final) <- left_join(fData(anno_final), anno_set)
rownames(fData(anno_final)) <- fData(anno_final)$PROBEID 

length(which(!is.na(fData(anno_final)$SYMBOL))) 

boxplot(anno_final)

#collapse multiple transcript cluster identifiers into one measure for the same gene
#Collapse multiple probes into one measure for the same gene (Max Mean)
fData = fData(anno_final)
ids = fData[, c("PROBEID", "SYMBOL")]  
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

#remove pseudogenes
df_pseudo = fData(anno_final)
no_of_pseudo = df_pseudo[grepl("pseudogene", df_pseudo$DESCRIPTION),]
f_filbypseudogene = df_pseudo[!grepl("pseudogene", df_pseudo$DESCRIPTION),]
ids_to_match_pseudogene <- (featureNames(anno_final) %in% f_filbypseudogene$PROBEID)
anno_final = subset(anno_final, ids_to_match_pseudogene)

#remove computationally-predicted genes
df_predict = fData(anno_final)
no_of_predict = df_predict[grepl("PREDICTED", df_pseudo$DESCRIPTION),]
f_filbypredict = df_predict[!grepl("PREDICTED", df_predict$DESCRIPTION),]
ids_to_match_predict <- (featureNames(anno_final) %in% f_filbypredict$PROBEID)
anno_final = subset(anno_final, ids_to_match_predict)


# limma differential expression analysis ----------------------------------


#define groups (organize in folder beforehand)
groups <- factor(c(rep("SjD", 8), rep("Healthy", 6)))

#set up design matrix for limma, either 0 or 1 for each group for the comparison
design <- model.matrix(~0 + groups)

#set each design matrix column to either Healthy or SjD
colnames(design) <- levels(groups)

contrast.matrix <- makeContrasts(SjDvsHealthy = SjD - Healthy, levels = design)

# Fit the model on the filtered dataset and contrast matrix
fit2 <- contrasts.fit(lmFit(anno_final, design), contrast.matrix)

#performs bayesian smoothing on the data
fit2 <- eBayes(fit2)

#BH FDR correction
results <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH")

hist(results$P.Value, col = brewer.pal(3, name = "Set2")[3],
     main = "SjD vs NonSjD MSG", xlab = "p-values")

gene_for_up_down_set <- bitr(unique(results$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db) 

DEG_for_up_down_set <- results %>%
  mutate(ENTREZID = mapIds(org.Hs.eg.db, keys = SYMBOL, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")) %>%
  filter(!is.na(ENTREZID)) %>% 
  group_by(ENTREZID) %>%
  filter(abs(t) == max(abs(t))) %>%
  dplyr::slice(1) %>%
  ungroup()

# Create the named ranked list for GSEA
ranked_genes <- DEG_for_up_down_set$t
names(ranked_genes) <- DEG_for_up_down_set$ENTREZID
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

# Map to Hallmark Gene Pathways
m_t2g <- msigdbr(species = "Homo sapiens", category = "H")[, c("gs_name", "entrez_gene")]

# Run GSEA
set.seed(1234)
gsea_res <- GSEA(geneList = ranked_genes, TERM2GENE = m_t2g)

# View top results
head(gsea_res)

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
agilent_gsea_dotplot <- enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets", title = "(Chiorini) Hallmark Enriched Pathways in SjD (n=8) vs NonSjD (n=6) MSG RNA, arranged by Gene Ratio") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
        title = element_text(size = 8), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/03_agilent_output/agilent_gsea_dotplot.pdf", plot = agilent_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
agilent_gsea_ridgeplot <- ridgeplot(gsea_res) + labs(x = "LogFC", title = "(Chiorini) Hallmark Enriched Pathways in SjD (n=8) vs. nonSjD (n=6) MSG RNA, arranged by LogFC") + 
  theme(axis.text.y = element_text(size=6), axis.text.x = element_text(size = 8), 
  title = element_text(size=8), plot.title.position = "plot", plot.title = element_text(hjust=0.5, face = "bold"))

ggsave("output/03_agilent_output/agilent_gsea_ridgeplot.pdf", plot = agilent_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), 
                            base_size = 9, title = "(Chiorini) Overlayed GSEA Plots of Enriched Hallmark Pathways, n=14")

#since GSEAplot2 is 3 plots stitched together, fixing the legend requires modifying
#one in particular. Theme() doesn't work on the full one
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", legend.text = element_text(size=5))

ggsave("output/03_agilent_output/agilent_gsea_fullgseaplot.pdf", plot = full_gsea_plot, width = 8, height = 6, useDingbats = FALSE)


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
fr_graph <- ggraph(cnet_graph, layout = "fr") + geom_edge_link(alpha = 0.4, color = "gray50") +
  geom_node_point(aes(color = type, size = type)) +
  geom_node_text(aes(label = name), repel = TRUE, box.padding = 0.5, size = 2, max.overlaps = 15) +
  scale_color_manual(values = c("Pathway" = "#B8860B", "Gene" = "#808080")) +
  scale_size_manual(values = c("Pathway" = 5, "Gene" = 3)) +
  theme_void() +
  labs(
    title = "(Chiorini) Gene-Pathway Concept Network (cnet) for GSEA Leading Edge, n=14",
    subtitle = "Core-enriched genes associated with 4 or more hallmark pathways",
    color = "Node Type",
    size = "Node Type")

ggsave("output/03_agilent_output/agilent_fr_leadingedge_graph.pdf", plot = fr_graph, width = 8, height = 6, useDingbats = FALSE)

# principle component analysis --------------------------------------------



#Extract expression values from your expression_set
expr_matrix <- exprs(anno_final)

#Transpose the matrix so the rows and columns are flipped (samples = rows, genes = columns)
pca_data <- t(expr_matrix)

# 1. Calculate the variance for each column
col_variances <- apply(pca_data, 2, var)

# 2. Keep only columns where the variance is greater than 0
pca_data_filtered <- pca_data[, col_variances > 0]

# 3. Run your PCA on the filtered data
pca_res <- prcomp(pca_data_filtered, center = TRUE, scale. = FALSE)

#Calculate percentage of variance for each component
var_explained <- pca_res$sdev^2 / sum(pca_res$sdev^2)

#Create a dataframe for plotting
pca_df <- data.frame(PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], Group = groups) 
pca_df$sample_names <- colnames(anno_final)

#generate PCA of samples
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) + geom_point(size = 3) +
  geom_text_repel(aes(label = sample_names), size = 3, max.overlaps = Inf) +
  theme_minimal() +
  labs(
    title = "(Chiorini) Filtered PCA of SjD vs NonSjD Microarray Samples, n=14",
    x = paste0("PC1: ", round(var_explained[1]*100, 1), "% variance"),
    y = paste0("PC2: ", round(var_explained[2]*100, 1), "% variance"))

ggsave("output/03_agilent_output/agilent_pca.pdf", plot = pca_plot, width = 8, height = 6, useDingbats = FALSE)


# clustered heatmap with dendogram ----------------------------------------



#Calculate variance for each gene (row)
gene_variance <- apply(exprs(anno_final), 1, var)

#Select the top 1000 most variable genes (to save memory)
top_genes_heatmap <- exprs(anno_final)[order(gene_variance, decreasing = TRUE)[1:1000], ]

#Create the heatmap with this filtered, manageable dataset
agilentheatmap <- pheatmap(top_genes_heatmap, scale = "row", clustering_method = "ward.D2", main = "(Chiorini) Clustered Heatmap (Top 1000 Variable Genes)",
         show_rownames = FALSE)

ggsave("output/03_agilent_output/agilent_clustered_heatmap.pdf", plot = agilentheatmap, width = 8, height = 6, useDingbats = FALSE)