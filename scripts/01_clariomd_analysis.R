# -------------------------------------------------------------------------
#Title: Analysis of SjD and nonSjD ClariomD Microarray data
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/21/26
#R version: 4.5.1
#Description: Program that loads in human clariomd microarray cel files, normalizes,
#             performs prefiltering, differential expression analysis, GSEA, leading edge analysis
#             and ORA with various graphical representations
#Input files: 

#data/raw/clariom_data (folder of sequential .cel files)

#Output files: 

#output/01_clariomd_output/clariomd_gsea_ridgeplot.pdf
#output/01_clariomd_output/clariomd_gsea_dotplot.pdf
#output/01_clariomd_output/clariomd_gsea_fullgseaplot.pdf
#output/01_clariomd_output/clariomd_fr_leadingedge_graph.pdf
#output/01_clariomd_output/clariomd_pca.pdf
#output/01_clariomd_output/clariomd_clustered_heatmap.pdf

#Output data in R environment used by following scripts:

#expr_clariom

#Resources consulted for drafting, testing, and debugging:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706
#Gemini 3.1 Pro
#https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

# Load in and normalize+filter data ------------------------------------------------------------

source("scripts/00_libraries.R")

#load in .CEL files
cel_folder <- "data/raw/clariomd_data"
cel_files <- list.celfiles(cel_folder, full.names = TRUE)

#bypass the automatic check by setting an internal option (debug by gemini)
options(oligo.check.chip = FALSE)

#read the files without the argument, we are relying on the option we set above instead of the function argument
raw_data <- read.celfiles(cel_files)

###The following code to filter the data and perform limma and GSEA was adapted from 
#https://rpubs.com/freddymm/678706, Zhoufan Mou, a postdoc at Exeter who did a similar analysis
#on prostate cancer microarray samples

#He wrote a paper https://pubmed.ncbi.nlm.nih.gov/36033512/ which describes the program logic

#the RMA command normalizes the dataset
expression_set <- oligo::rma(raw_data)

#set the annotation to clariomd human dataset
expression_set <- annotateEset(expression_set, pd.clariom.d.human)

#Step one of filtering: cutoff all genes that don't have a mean expression past a noise threshold

#the first step is to get the row means, then perform a shorth cutoff
means_sjd <- rowMeans(exprs(expression_set))
sh_cutoff <- shorth(means_sjd)

#this histogram with abline demonstrates the cutoff in the reads, verify it cuts off right after the peak
man_threshold <- sh_cutoff  
hist_res <- hist(means_sjd, 100, col = "azure3", freq = FALSE, 
                    main = "Histogram of the mean intensities with cutoff line",
                    border = "antiquewhite4",
                    xlab = "Mean intensities")

abline(v = man_threshold, col = "coral4", lwd = 2)

#removes all genes under the threshold from the expression set
# expression_set_filtered <- expression_set[means_sjd >=sh_cutoff,] # number of probes passed the shorth cutoff

#step 2 of filtering: to avoid including genes that slipped by filter 1 from an outlier, remove genes that 
#don't have above-shorth expression in at least the lowest number of samples in a given group

#set this to the # of samples in the smallest group being compared
samples_cutoff = 6

#filter the expression set row-by-row (starting at 1, since that's the second argument). 
#sum function checks the probe expression to see if it exceeds the shorth cutoff/man threshold
#then checks if the number of probes exceeding the threshold is >= the sample # cutoff
idx_man_threshold <- apply(exprs(expression_set), 1,function(x){sum(x > man_threshold) >=samples_cutoff})

#to apply the threshold, we make a new data frame that is a subset of the previous filtered set
manfiltered_set <- subset(expression_set, idx_man_threshold)

#step 3 of filtering: remove unannotated transcript clusters that have no interpretability

#retrieve the feature-level data (fData) from the manfiltered set, which contains the useful part we're interested in
anno_set <- fData(manfiltered_set)

#make a subset of entries with symbols (!is.na() returns true if there is a symbol in the SYMBOL column)
#this removes genes without symbols
anno_set <- subset(anno_set, !is.na(SYMBOL))

#step 4 of filtering: collapse identical probes that map to different genes

#group the filtered dataframe by probeid
anno_grouped <- group_by(anno_set, PROBEID) 

#list out all the distinct IDs and the corresponding frequency
anno_summarized <- dplyr::summarize(anno_grouped, no_of_matches = n_distinct(SYMBOL)) 

#filter for the IDs that map to more than one target
anno_filtered <- filter(anno_summarized, no_of_matches > 1) 

#matching the probes that need to be removed
ids_to_exlude <- (featureNames(manfiltered_set) %in% anno_filtered$PROBEID) 

#filter out the probes having multiple mappings; and create the final ExpressionSet
anno_final <- subset(manfiltered_set, !ids_to_exlude) 

#since we just performed a dplyr filtering, we need to now fix the structure of the set

#change the probeIDs to what the rownames are
fData(anno_final)$PROBEID <- rownames(fData(anno_final))

#join together the annotations with the filtered annotated set
fData(anno_final) <- left_join(fData(anno_final), anno_set)

#returns the probeIDs to the rownames so bioconductor doesn't get mad
rownames(fData(anno_final)) <- fData(anno_final)$PROBEID 

#data should be distributed roughly as normal 
boxplot(anno_final)

#step 5 of filtering: remove genes that we can't interpret

#remove Aceview uncharacterized transcripts
#make a clean dataframe
df_Aceview = fData(anno_final)

#searches the gene name column for the characters "AceView" (for reference)
no_of_AceView = df_Aceview[grepl("AceView", df_Aceview$GENENAME),]

#does the opposite, makes frame with only non aceview
f_filbyAceView = df_Aceview[!grepl("AceView", df_Aceview$GENENAME),]

#Makes a guide that includes a true/false depending if it is in the filtered AceView dataframe
ids_to_match_AceView <- (featureNames(anno_final) %in% f_filbyAceView$PROBEID)

#Subsets the annotated final expression set
anno_final = subset(anno_final, ids_to_match_AceView)

#remove pseudogenes by the same logic as AceView
df_pseudo = fData(anno_final)
no_of_pseudo = df_pseudo[grepl("pseudogene", df_pseudo$GENENAME),]
f_filbypseudogene = df_pseudo[!grepl("pseudogene", df_pseudo$GENENAME),]
ids_to_match_pseudogene <- (featureNames(anno_final) %in% f_filbypseudogene$PROBEID)
anno_final = subset(anno_final, ids_to_match_pseudogene)

#remove genes without gene name by the same logic as AceView
df_threebar = fData(anno_final)
no_of_threebar = df_threebar[grepl("---", df_threebar$GENENAME),]
f_filbythree = df_threebar[!grepl("---", df_threebar$GENENAME),]
ids_to_match_threebar <- (featureNames(anno_final) %in% f_filbythree$PROBEID)
anno_final = subset(anno_final, ids_to_match_threebar)

#collapse multiple transcript cluster identifiers into one measure for the same gene
fData = fData(anno_final)
n_occur <- data.frame(table(fData$SYMBOL))
n_occur<-n_occur[n_occur$Freq > 1,]

ids = fData(anno_final)[,c(1,3)]  ## only need the probesetIDs (1st column) and gene symbols (3rd column)
ids = ids[ids[,2] != '',]  ## get rid of 'NA' gene symbols 86161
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

anno_final_clariom <- anno_final


# Limma differential expression analysis + GSEA  ------------------------------------------------------------------



#define groups (organize in folder beforehand)
groups <- factor(c(rep("Healthy", 6), rep("SjD", 6)))

#set up design matrix for limma, either 0 or 1 for each group for the comparison
design <- model.matrix(~0 + groups)

#set each design matrix column to either Healthy or SjD
colnames(design) <- levels(groups)

#set up the contrast matrix to compare the groups
contrast.matrix <- makeContrasts(SjDvsHealthy = SjD - Healthy, levels = design)

#fit the linear model to the data
datafit <- contrasts.fit(lmFit(anno_final, design), contrast.matrix)

#performs bayesian smoothing on the data
datafit <- eBayes(datafit)

#BH FDR correction to account for the number of comparisons
results <- topTable(datafit, coef = 1, number = Inf, adjust.method = "BH")

#This is a diagnostic check to see if the null hypothesis are uniformly distributed
hist(results$P.Value, col = brewer.pal(3, name = "Set2")[3],
     main = "SjD vs NonSjD MSG", xlab = "p-values")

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

# Leading edge analysis part 1 --------------------------------------------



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


# Plots and visualizations of GSEA ----------------------------------------

#visualize the hallmark enriched pathways by gene ratio using dotplot function
clariomd_gsea_dotplot <- enrichplot::dotplot(gsea_res, showCategory = length(all_gene_symbols)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in SjD (n=6) vs NonSjD (n=6) MSG RNA, arranged by Gene Ratio") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), 
  title = element_text(size = 9), plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/01_clariomd_output/clariomd_gsea_dotplot.pdf", plot = clariomd_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)


#visualize the hallmark enriched pathways by LogFC using ridgeplot function
clariomd_gsea_ridgeplot <- ridgeplot(gsea_res) + labs(x = "LogFC", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in SjD (n=6) vs. nonSjD (n=6) MSG RNA, arranged by LogFC") + 
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8), title = element_text(size = 9), plot.title.position = "plot", 
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/01_clariomd_output/clariomd_gsea_ridgeplot.pdf", plot = clariomd_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), 
  base_size = 9, title = "Overlayed GSEA Plots of Enriched Hallmark Pathways, n=8")

#since GSEAplot2 is 3 plots stitched together, fixing the legend requires modifying
#one in particular. Theme() doesn't work on the full one
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
  legend.text = element_text(size = 5))

ggsave("output/01_clariomd_output/clariomd_gsea_fullgseaplot.pdf", plot = full_gsea_plot, width = 8, height = 6, useDingbats = FALSE)

# Leading edge -> plotting ---------------------------------------------------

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

#Center should always be set to true, scale has some controversy but I think it enables a more
#balanced set of principle components, as opposed to a graph dominated by PC1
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
sig_genes <- results %>%
  filter(P.Value < 0.1 & abs(logFC) > 1)

#Extract and map the unique Entrez IDs for the significant genes
sig_entrez <- bitr(unique(sig_genes$SYMBOL), 
                   fromType = "SYMBOL", 
                   toType = "ENTREZID", 
                   OrgDb = org.Hs.eg.db)$ENTREZID

#perform ora using BP (biological process)
ora_go <- enrichGO(gene          = sig_entrez,
                   OrgDb         = org.Hs.eg.db,
                   ont           = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.05,
                   readable      = TRUE)

# # Visualize GO ORA with a Dotplot
# enrichplot::dotplot(ora_go, showCategory = 15) + 
#   labs(title = "(Moutsopoulos) ORA of GO Biological Processes (Significant DEGs)") +
#   theme(plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
#         axis.text.y = element_text(size = 7))



