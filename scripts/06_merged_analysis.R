# -------------------------------------------------------------------------
#Title: Analysis of merged SjD vs Non_SjD Microarray dataset
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 8/24/26
#R version: 4.5.1
#Description: Program that takes in processed SjD dataset dataframes from scripts prior, merges them, and performs
#             downstream processing such as batch correction, differential expression analysis, and plotting

#Resources consulted:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706
#Gemini 3.1, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html were employed in 
#helping draft, test, and debug this program. 

source("scripts/00_libraries.R")

# Merge the datasets ------------------------------------------------------

#extract log2 expression matrices for each platform with Symbols
#data was prefiltered in part to reduce unexpected behavior at this step
expr_clariom <- exprs(anno_final_clariom)
rownames(expr_clariom) <- fData(anno_final_clariom)$SYMBOL
expr_hgu133 <- exprs(anno_final_hgu133)
rownames(expr_hgu133) <- fData(anno_final_hgu133)$SYMBOL
expr_agilent <- exprs(anno_final_agilent)
rownames(expr_agilent) <- fData(anno_final_agilent)$SYMBOL
expr_gse40568 <- exprs(anno_final_gse40568)
rownames(expr_gse40568) <- fData(anno_final_gse40568)$SYMBOL
expr_gse80805 <- exprs(anno_final_gse80805)
rownames(expr_gse80805) <- fData(anno_final_gse80805)$SYMBOL

#identify the common genes shared between them
common_genes <- intersect(intersect(intersect(intersect(rownames(expr_clariom), rownames(expr_hgu133)), rownames(expr_agilent)), rownames(expr_gse40568)), rownames(expr_gse80805))

#subset each platform with only intersecting genes
expr_clariom_sub <- expr_clariom[common_genes, ]
expr_hgu133_sub <- expr_hgu133[common_genes, ]
expr_agilent_sub <- expr_agilent[common_genes, ]
expr_gse40568_sub <- expr_gse40568[common_genes, ]
expr_gse80805_sub <- expr_gse80805[common_genes, ]

#merge the datasets. They are all in the right order because of the common genes intersect function
expr_combined <- cbind(expr_clariom_sub, expr_hgu133_sub, expr_agilent_sub, expr_gse40568_sub, expr_gse80805_sub)

#relabel samples for clean visualization downstream
sample_names_clean <- c("ClariomD_Healthy1", "ClariomD_Healthy2", "ClariomD_Healthy3", "ClariomD_Healthy4",
                        "ClariomD_Healthy5", "ClariomD_Healthy6", "ClariomD_SjD1", "ClariomD_SjD2", 
                        "ClariomD_SjD3", "ClariomD_SjD4", "ClariomD_SjD5", "ClariomD_SjD6", 
                        "GSM569477", "GSM569473", "GSM569474", "GSM569475", "GSM569476", "GSM569478",
                        "GSM569479", "GSM569480", "GSM569481", "GSM569482", "GSM569484", "GSM569485",
                        "GSM569471", "GSM569472", "GSM569483",
                        "GSM3657186", "GSM3657187", "GSM3657188", "GSM3657189", "GSM3657190", "GSM3657191",
                        "GSM3657192", "GSM3657193", "GSM3657194", "GSM3657195", "GSM3657196", "GSM3657197",
                        "GSM3657198", "GSM3657199",
                        "GSM1389608", "GSM1389609", "GSM1389610", "GSM1389611", "GSM1389612","GSM1389618", "GSM1389619", "GSM1389620",
                        "GSM2137747", "GSM2137748","GSM2137749","GSM2137750")
#rename the columns
colnames(expr_combined) <- sample_names_clean

# Set up and run limma comparisons ----------------------------------------

#define the batches for comBat and limma covariate correction
batch <- c(rep("ClariomD", ncol(expr_clariom_sub)),
           rep("HGU133", ncol(expr_hgu133_sub)),
           rep("Agilent", ncol(expr_agilent_sub)),
           rep("HGU133_2", ncol(expr_gse40568_sub)),
           rep("HGU219", ncol(expr_gse80805_sub)))

#the ordering of the vector simply follows the order of the merged2 matrix
condition <- c(rep("Non_SjD", 6), 
               rep("Lower_Severity", 6), 
               rep("Non_SjD", 5), 
               rep("Lower_Severity", 7),
               rep("Higher_Severity", 3),
               rep("Lower_Severity", 7), 
               rep("Higher_Severity", 1),
               rep("Non_SjD", 6),
               rep("Lower_Severity", 1),
               rep("Higher_Severity", 1),
               rep("Lower_Severity", 3),
               rep("Non_SjD", 3),
               rep("Lower_Severity", 1),
               rep("Higher_Severity", 1),
               rep("Non_SjD", 2))

#for full scale analysis, the conditions remain the same other than merging the SjD subgroups
broader_condition <- c(rep("Non_SjD", 6), 
                       rep("SjD", 6), 
                       rep("Non_SjD", 5), 
                       rep("SjD", 7),
                       rep("SjD", 3),
                       rep("SjD", 7), 
                       rep("SjD", 1),
                       rep("Non_SjD", 6),
                       rep("SjD", 5),
                       rep("Non_SjD", 3),
                       rep("SjD", 2),
                       rep("Non_SjD", 2))

#turn the group vectors into factor with levels for use in the model matrix
groups <- factor(condition, levels = c("Non_SjD", "Lower_Severity", "Higher_Severity"))
broader_groups <- factor(broader_condition, levels = c("Non_SjD", "SjD"))

#include platform as covariate
platform <- factor(batch)
design <- model.matrix(~0 + groups + platform)
broader_design <- model.matrix(~0 + broader_groups + platform)

#set each design matrix column
colnames(design)[1:3] <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
colnames(broader_design)[1:2] <- c("Non_SjD", "SjD")

#set up the contrast matrix to compare the groups
contrast.matrix <- makeContrasts(Lower_Severity_vs_Non_SjD = Lower_Severity - Non_SjD,  
                                 Higher_Severity_vs_Lower_Severity = Higher_Severity - Lower_Severity,       
                                 Higher_Severity_vs_Non_SjD = Higher_Severity - Non_SjD,   
                                 levels = design)
broader_contrast.matrix <- makeContrasts(SjD_vs_Non_SjD = SjD - Non_SjD,
                                         levels = broader_design)

#fit the linear model to the data
datafit <- lmFit(expr_combined, design)
datafit <- contrasts.fit(datafit, contrast.matrix)
datafit <- eBayes(datafit)

broader_datafit <- lmFit(expr_combined, broader_design)
broader_datafit <- contrasts.fit(broader_datafit, broader_contrast.matrix)
broader_datafit <- eBayes(broader_datafit)

#generate differential expression results tables for each pairwise comparison
results_onset <- topTable(datafit, coef = "Lower_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")
results_progression <- topTable(datafit, coef = "Higher_Severity_vs_Lower_Severity", number = Inf, adjust.method = "BH")
results_drastic <- topTable(datafit, coef = "Higher_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")
results_broad <- topTable(broader_datafit, coef = "SjD_vs_Non_SjD", number = Inf, adjust.method = "BH")

results_onset$SYMBOL <- rownames(results_onset)
results_progression$SYMBOL <- rownames(results_progression)
results_drastic$SYMBOL <- rownames(results_drastic)
results_broad$SYMBOL <- rownames(results_broad)

# volcano plots -----------------------------------------------------------

#broader results
results_broad <- results_broad %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_broad$Expression <- factor(results_broad$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_broad <- ggplot(data = results_broad, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_broad.pdf", plot = volcano_broad, width = 8, height = 6, useDingbats = FALSE)

sum(results_broad$Expression == "Up", na.rm = TRUE)
sum(results_broad$Expression == "Down", na.rm = TRUE)

#early onset results
results_onset <- results_onset %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_onset$Expression <- factor(results_onset$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_onset <- ggplot(data = results_onset, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_onset.pdf", plot = volcano_onset, width = 8, height = 6, useDingbats = FALSE)

sum(results_onset$Expression == "Up", na.rm = TRUE)
sum(results_onset$Expression == "Down", na.rm = TRUE)

#Higher_Severityr progression results
results_progression <- results_progression %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_progression$Expression <- factor(results_progression$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_progression <- ggplot(data = results_progression, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_prog.pdf", plot = volcano_progression, width = 8, height = 6, useDingbats = FALSE)

sum(results_progression$Expression == "Up", na.rm = TRUE)
sum(results_progression$Expression == "Down", na.rm = TRUE)

#drastic results
results_drastic <- results_drastic %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_drastic$Expression <- factor(results_drastic$Expression, 
                                         levels = c("Up", "Down", "Not Significant"))
volcano_drastic <- ggplot(data = results_drastic, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_drastic.pdf", plot = volcano_drastic, width = 8, height = 6, useDingbats = FALSE)

sum(results_drastic$Expression == "Up", na.rm = TRUE)
sum(results_drastic$Expression == "Down", na.rm = TRUE)

# Run GSEA ----------------------------------------------------------------

#make lists of all results t statistic and symbol
ranked_genes_onset <- setNames(results_onset$t, results_onset$SYMBOL)
ranked_genes_progression <- setNames(results_progression$t, results_progression$SYMBOL)
ranked_genes_drastic <- setNames(results_drastic$t, results_drastic$SYMBOL)
ranked_genes_broad <- setNames(results_broad$t, results_broad$SYMBOL)

#sort the lists by t statistic
ranked_genes_onset <- sort(ranked_genes_onset, decreasing = TRUE)
ranked_genes_progression <- sort(ranked_genes_progression, decreasing = TRUE)
ranked_genes_drastic <- sort(ranked_genes_drastic, decreasing = TRUE)
ranked_genes_broad <- sort(ranked_genes_broad, decreasing = TRUE)

#set seed and database for GSEA
set.seed(1234)
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

#run GSEA with ranked gene list against hallmark human pathways
gsea_res_onset <- GSEA(geneList = ranked_genes_onset, TERM2GENE = m_t2g, eps = 0)
gsea_res_progression <- GSEA(geneList = ranked_genes_progression, TERM2GENE = m_t2g, eps = 0)
gsea_res_drastic <- GSEA(geneList = ranked_genes_drastic, TERM2GENE = m_t2g, eps = 0)
gsea_res_broad <- GSEA(geneList = ranked_genes_broad, TERM2GENE = m_t2g, eps = 0)

# leading edges -----------------------------------------------------------

#first convert the GSEA results into a clean new data frame
gsea_res_onset_df <- as.data.frame(gsea_res_onset)
gsea_res_progression_df <- as.data.frame(gsea_res_progression)
gsea_res_drastic_df <- as.data.frame(gsea_res_drastic)
gsea_res_broad_df <- as.data.frame(gsea_res_broad)

#create a list where each element is the hallmark pathway name and its core enriched genes
leading_edges_onset <- setNames(lapply(gsea_res_onset_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_onset_df$Description)
leading_edges_progression <- setNames(lapply(gsea_res_progression_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_progression_df$Description)
leading_edges_drastic <- setNames(lapply(gsea_res_drastic_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_drastic_df$Description)
leading_edges_broad <- setNames(lapply(gsea_res_broad_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_broad_df$Description)

#count frequency across pathways
gene_freq_onset <- sort(table(unlist(leading_edges_onset)), decreasing = TRUE)
gene_freq_progression <- sort(table(unlist(leading_edges_progression)), decreasing = TRUE)
gene_freq_drastic <- sort(table(unlist(leading_edges_drastic)), decreasing = TRUE)
gene_freq_broad <- sort(table(unlist(leading_edges_broad)), decreasing = TRUE)

#make a dataframe of count frequencies
gene_freq_onset_df <- data.frame(SYMBOL = names(gene_freq_onset), pathway_count = as.integer(gene_freq_onset), stringsAsFactors = FALSE)
gene_freq_progression_df <- data.frame(SYMBOL = names(gene_freq_progression), pathway_count = as.integer(gene_freq_progression), stringsAsFactors = FALSE)
gene_freq_drastic_df <- data.frame(SYMBOL = names(gene_freq_drastic), pathway_count = as.integer(gene_freq_drastic), stringsAsFactors = FALSE)
gene_freq_broad_df <- data.frame(SYMBOL = names(gene_freq_broad), pathway_count = as.integer(gene_freq_broad), stringsAsFactors = FALSE)

#attach pathways membership string to each gene
gene_freq_onset_df$pathways <- sapply(gene_freq_onset_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_onset))
  paste(pathways, collapse = "; ")})

gene_freq_progression_df$pathways <- sapply(gene_freq_progression_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_progression))
  paste(pathways, collapse = "; ")})

gene_freq_drastic_df$pathways <- sapply(gene_freq_drastic_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_drastic))
  paste(pathways, collapse = "; ")})

gene_freq_broad_df$pathways <- sapply(gene_freq_broad_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_broad))
  paste(pathways, collapse = "; ")})

# GSEA figure plots -------------------------------------------------------

#Make GSEA results into dotplots

#visualize the hallmark enriched pathways by gene ratio using dotplot function
merged2_onset_gsea_dotplot <- enrichplot::dotplot(gsea_res_onset, showCategory = length(all_gene_symbols_onset)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_onset_gsea_dotplot.pdf", plot = merged2_onset_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

merged2_prog_gsea_dotplot <- enrichplot::dotplot(gsea_res_progression, showCategory = length(all_gene_symbols_progression)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_prog_gsea_dotplot.pdf", plot = merged2_prog_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

merged2_drastic_gsea_dotplot <- enrichplot::dotplot(gsea_res_drastic, showCategory = length(all_gene_symbols_drastic)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets", title = "Hallmark Enriched Pathways in Early/Intermediate vs Non SjD MSG RNA") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_drastic_gsea_dotplot.pdf", plot = merged2_drastic_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

merged2_broad_gsea_dotplot <- enrichplot::dotplot(gsea_res_broad, showCategory = length(all_gene_symbols_broad)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_broad_gsea_dotplot.pdf", plot = merged2_broad_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

#Make GSEA results into ridgeplots

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
merged2_onset_gsea_ridgeplot <- ridgeplot(gsea_res_onset) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_onset_gsea_ridgeplot.pdf", plot = merged2_onset_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

merged2_prog_gsea_ridgeplot <- ridgeplot(gsea_res_progression) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_prog_gsea_ridgeplot.pdf", plot = merged2_prog_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

merged2_drastic_gsea_ridgeplot <- ridgeplot(gsea_res_drastic) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_drastic_gsea_ridgeplot.pdf", plot = merged2_drastic_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

merged2_broad_gsea_ridgeplot <- ridgeplot(gsea_res_broad) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_broad_gsea_ridgeplot.pdf", plot = merged2_broad_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

# Batch Correction and PCA ------------------------------------------------

#run a pca of the non-batch corrected data
pca_before <- prcomp(t(expr_combined), scale. = TRUE)
pca_data_before <- data.frame(
  Sample = rownames(pca_before$x),
  PC1 = pca_before$x[, 1],
  PC2 = pca_before$x[, 2],
  Platform = batch,      
  Condition = broader_condition   
)
pcaplot1 <- ggplot(pca_data_before, aes(x = PC1, y = PC2, color = Platform, shape = Condition)) + geom_point(size = 3) +
  theme_minimal() + labs(x = paste0("PC1: ", round(percent_var[1]*100, 1), "% variance"), y = paste0("PC2: ", round(percent_var[2]*100, 1), "% variance"))
ggsave("output/06_merged_output/merged2_pca_beforecorrect.pdf", plot = pcaplot1, width = 8, height = 6, useDingbats = FALSE)


#set the mod for batch correction (biological condition to preserve, set as broader condition)
mod <- model.matrix(~as.factor(broader_condition))

#run ComBat
expr_batchcorrected <- ComBat(dat = expr_combined, batch = batch, mod = mod, par.prior = TRUE)

#run a pca after batch correction
pca_after <- prcomp(t(expr_batchcorrected), scale. = TRUE)
pca_data_after <- data.frame(
  Sample = rownames(pca_after$x),
  PC1 = pca_after$x[, 1],
  PC2 = pca_after$x[, 2],
  Platform = batch,      
  Condition = broader_condition   
)
pcaplot2 <- ggplot(pca_data_after, aes(x = PC1, y = PC2, color = Platform, shape = Condition)) + geom_point(size = 3) +
  theme_minimal() + labs(x = paste0("PC1: ", round(percent_var[1]*100, 1), "% variance"), y = paste0("PC2: ", round(percent_var[2]*100, 1), "% variance"))
ggsave("output/06_merged_output/merged2_pca_aftercorrect.pdf", plot = pcaplot2, width = 8, height = 6, useDingbats = FALSE)


# PCA/clustering with focus score labels ----------------------------------

#Pseudocode

#make vector of "<1", "1-2", "2-3", "3-4", none?
#Apply vector as label in pca

#Option 2, similar to prior paper
#make same vector, apply as label in unsupervised clustering


focus_scores <- c("0", "0", "0", "0", "0", "0", #Healthy ClariomD 
                  "1-1.5", "2.2", "1.97", "2", "1.2", "1.5", #SjD ClariomD
                  NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, #The 2012 paper
                  "<=2", "<=2", "<=2", "<=2", "<=2", "<=2", "<=2", "<=2", #Chiorini sjd
                  "0", "0", "0", "0", "0", "0", #Chiorini healthy
                  NA, NA, NA, NA, NA, NA, NA, NA, #japan igg study
                  NA, NA, NA, NA)  #japan small study

tarpley_scores <- c(NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, #our data
                    "0", "0", "0", "0", "0", "1", "1", "1", "1", "1", "2", "2", "2", "3-4", "3-4", #Mout
                    NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, #chiorini
                    NA, NA, NA, NA, NA, NA, NA, NA, #japan igg study
                    NA, NA, NA, NA) #japan small study

ggplot(pca_data_after, aes(x = PC1, y = PC2, color = tarpley_scores, shape = Condition)) + geom_point(size = 3) +
  theme_minimal() + labs(x = paste0("PC1: ", round(percent_var[1]*100, 1), "% variance"), y = paste0("PC2: ", round(percent_var[2]*100, 1), "% variance"))


# Unsupervised Clustering Heatmap -----------------------------------------

#all heatmap color annotation guides for plots
anno_colors_full <- list(Condition = c(Higher_Severity = "#BD0026", Lower_Severity = "#FD8D3C", Non_SjD = "#3182bd"))
anno_colors_noearly <- list(Condition = c(Higher_Severity = "#BD0026", Non_SjD = "#3182bd"))
anno_colors_nonon <- list(Condition = c(Higher_Severity = "#BD0026", Lower_Severity = "#FD8D3C"))
anno_colors_nolate <- list(Condition = c(Lower_Severity = "#FD8D3C", Non_SjD = "#3182bd"))
anno_colors_broad <- list(Condition = c(SjD = "#E31A1C", Non_SjD = "#3182bd"))

#all heatmap condition exclusions for pairwise plots
condition_nolate <- condition[!condition %in% c("Higher_Severity")]
condition_nonon <- condition[!condition %in% c("Non_SjD")]
condition_noearly <- condition[!condition %in% c("Lower_Severity")]

#calculate variance for each gene and pick the top 1000
gene_variance <- apply(expr_batchcorrected, 1, var)
top_genes_heatmap <- expr_batchcorrected[order(gene_variance, decreasing = TRUE)[1:1000], ]
anno_data <- data.frame(Condition = condition, Focus_Score = focus_scores, Tarpley_Score = tarpley_scores, row.names = colnames(top_genes_heatmap))

#create the heatmap with this filtered, manageable dataset
merged2heatmap <- pheatmap(top_genes_heatmap, 
                           scale = "row", 
                           clustering_method = "ward.D2", 
                           show_rownames = FALSE, 
                           annotation_col = anno_data,
                           annotation_colors = anno_colors_full,
                           filename = "output/06_merged_output/merged2_clustered_heatmap.pdf",
                           width = 10,
                           height = 6)

# DEG Heatmaps ------------------------------------------------------------

#Broad upregulated genes

#filter and sort degs
sorted_by_fc <- results_broad[order(-results_broad$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:20]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

#order comparison
sortedtopheatmap <- top_genes_heatmap[, order(broader_condition == "SjD")]
anno_data = data.frame(Condition = broader_condition, row.names = colnames(top_genes_heatmap))

degheatmap <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_broad,
                       filename = "output/06_merged_output/merged2_degup_heatmap.pdf",
                       width = 10,
                       height = 6)

#Broad downregulated genes

#filter and sort degs
sorted_by_fc <- results_broad[order(results_broad$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:20]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]
anno_data = data.frame(Condition = broader_condition, row.names = colnames(top_genes_heatmap))

#order comparison
sortedtopheatmap <- top_genes_heatmap[, order(broader_condition == "SjD")]
degheatmap <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_broad,
                       filename = "output/06_merged_output/merged2_degdn_heatmap.pdf",
                       width = 10,
                       height = 6)

#onset downregulated genes

#filter and sort degs
sorted_by_fc <- results_onset[order(results_onset$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

#remove columns not applicable and order
top_genes_heatmap_nolate <- top_genes_heatmap[, condition != "Higher_Severity"]
sortedtopheatmap <- top_genes_heatmap_nolate[, order(condition_nolate == "Lower_Severity")]
anno_data <- data.frame(Condition = condition_nolate, row.names = colnames(top_genes_heatmap_nolate))

degheatmap_onsetdn <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       show_colnames = FALSE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_nolate,
                       filename = "output/06_merged_output/dn_onset_heatmap.pdf",
                       width = 8,
                       height = 6)

#onset upregulated genes 

sorted_by_fc <- results_onset[order(-results_onset$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_nolate <- top_genes_heatmap[, condition != "Higher_Severity"]
sortedtopheatmap <- top_genes_heatmap_nolate[, order(condition_nolate == "Lower_Severity")]
anno_data <- data.frame(Condition = condition_nolate, row.names = colnames(top_genes_heatmap_nolate))

degheatmap_onsetup <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_data,
                               annotation_colors = anno_colors_nolate,
                               filename = "output/06_merged_output/up_onset_heatmap.pdf",
                               width = 8,
                               height = 6)

#progression downregulated genes

sorted_by_fc <- results_progression[order(results_progression$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_nonon <- top_genes_heatmap[, condition != "Non_SjD"]
sortedtopheatmap <- top_genes_heatmap_nonon[, order(condition_nonon == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_nonon, row.names = colnames(top_genes_heatmap_nonon))

degheatmap_progdn <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                              show_colnames = FALSE,
                               annotation_col = anno_data,
                              annotation_colors = anno_colors_nonon,
                               filename = "output/06_merged_output/dn_prog_heatmap.pdf",
                               width = 8,
                               height = 6)

#progression upregulated genes

sorted_by_fc <- results_progression[order(-results_progression$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_nonon <- top_genes_heatmap[, condition != "Non_SjD"]
sortedtopheatmap <- top_genes_heatmap_nonon[, order(condition_nonon == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_nonon, row.names = colnames(top_genes_heatmap_nonon))

degheatmap_progup <- pheatmap(sortedtopheatmap, 
                              scale = "row", 
                              clustering_method = "ward.D2", 
                              cluster_cols = FALSE,
                              cluster_rows = TRUE,
                              show_rownames = TRUE,
                              show_colnames = FALSE,
                              annotation_col = anno_data,
                              annotation_colors = anno_colors_nonon,
                              filename = "output/06_merged_output/up_prog_heatmap.pdf",
                              width = 8,
                              height = 6)

#drastic downregulated genes

#filter and sort degs
sorted_by_fc <- results_drastic[order(results_drastic$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

#remove columns not applicable and order
top_genes_heatmap_nolate <- top_genes_heatmap[, condition != "Lower_Severity"]
sortedtopheatmap <- top_genes_heatmap_nolate[, order(condition_noearly == "Higher_Severity")]

anno_col <- data.frame(Condition = condition_noearly, row.names = colnames(top_genes_heatmap_nolate))

degheatmap_drasticdn <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_col,
                               annotation_colors = anno_colors_noearly,
                               filename = "output/06_merged_output/dn_drastic_heatmap.pdf",
                               width = 8,
                               height = 6)

#drastic upregulated genes 

sorted_by_fc <- results_drastic[order(-results_drastic$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_nolate <- top_genes_heatmap[, condition != "Lower_Severity"]
sortedtopheatmap <- top_genes_heatmap_nolate[, order(condition_noearly == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noearly, row.names = colnames(top_genes_heatmap_nolate))

degheatmap_drasticup <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_data,
                               annotation_colors = anno_colors_noearly,
                               filename = "output/06_merged_output/up_drastic_heatmap.pdf",
                               width = 8,
                               height = 6)







# Over representation Analysis ---------------------------------------------

#progression upregulated

#redundant sorting code, per above
sorted_by_fc <- results_progression[order(-results_progression$logFC), ]
significant_results2 <- subset(sorted_by_fc, adj.P.Val < 0.05)
geneList <- sorted_by_fc$logFC
names(geneList) <- rownames(sorted_by_fc)
geneList <- sort(geneList, decreasing = TRUE)

#Performs ORA
sig_up = subset(significant_results2, logFC > 0)

#Extract and map the unique Entrez IDs for the significant genes
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

#perform ora using BP
ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_progup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

#make cnet plot
edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_progup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#progression downregulated

sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_progdn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_progdn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#onset upregulated

sorted_by_fc <- results_onset[order(-results_onset$logFC), ]
significant_results2 <- subset(sorted_by_fc, adj.P.Val < 0.05)
geneList <- sorted_by_fc$logFC
names(geneList) <- rownames(sorted_by_fc)
geneList <- sort(geneList, decreasing = TRUE)

sig_up = subset(significant_results2, logFC > 0)
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_onsetup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_onsetup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#onset downregulated

#Performs ORA
sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_onsetdn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

# CNET commented out as ORA onset dn is empty, throws error
# edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
# connectplot <- cnetplot(edox, foldChange=geneList)
# ggsave("output/06_merged_output/merged2_cnetplot_onsetdn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#broad upregulated 

sorted_by_fc <- results_broad[order(-results_broad$logFC), ]
significant_results2 <- subset(sorted_by_fc, adj.P.Val < 0.05)
geneList <- sorted_by_fc$logFC
names(geneList) <- rownames(sorted_by_fc)
geneList <- sort(geneList, decreasing = TRUE)

sig_up = subset(significant_results2, logFC > 0)
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_broadup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_broadup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#broad downregulated 
sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_broaddn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

# edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
# connectplot <- cnetplot(edox, foldChange=geneList)
# ggsave("output/06_merged_output/merged2_cnetplot_broaddn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#drastic downregulated 
sorted_by_fc <- results_drastic[order(results_drastic$logFC), ]
significant_results2 <- subset(sorted_by_fc, adj.P.Val < 0.05)
geneList <- sorted_by_fc$logFC
names(geneList) <- rownames(sorted_by_fc)
geneList <- sort(geneList, decreasing = TRUE)

sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_drasticdn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_drasticdn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)



sig_up = subset(significant_results2, logFC > 0)
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_drasticup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_drasticup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)


# Violin plots (Would be better served by a looping function but currently still in flux) ------------------------------------------------------------

#For now I will just make the top 3 hits for each per the viper stuff

#Cxcl9
p_early <- results_onset["CXCL9", "adj.P.Val"]
p_late <- results_progression["CXCL9", "adj.P.Val"]
p_drastic <- results_drastic["CXCL9", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["CXCL9", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")

y_max <- max(top_deg$expression)

top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))
violin_CXCL9 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Cxcl9") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_Cxcl9.pdf", plot = violin_CXCL9, width = 6, height = 6, useDingbats = FALSE)


#IFI44L
p_early <- results_onset["IFI44L", "adj.P.Val"]
p_late <- results_progression["IFI44L", "adj.P.Val"]
p_drastic <- results_drastic["IFI44L", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["IFI44L", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_IFI44L <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Ifi44l") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/06_merged_output/violin_Ifi44l.pdf", plot = violin_IFI44L, width = 6, height = 6, useDingbats = FALSE)

#IFI44
p_early <- results_onset["IFI44", "adj.P.Val"]
p_late <- results_progression["IFI44", "adj.P.Val"]
p_drastic <- results_drastic["IFI44", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["IFI44", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_IFI44 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Ifi44") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_Ifi44.pdf", plot = violin_IFI44, width = 6, height = 6, useDingbats = FALSE)

#CCL18
p_early <- results_onset["CCL18", "adj.P.Val"]
p_late <- results_progression["CCL18", "adj.P.Val"]
p_drastic <- results_drastic["CCL18", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["CCL18", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_CCL18 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Ccl18") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_ccl18.pdf", plot = violin_CCL18, width = 6, height = 6, useDingbats = FALSE)


#IGSF6
p_early <- results_onset["IGSF6", "adj.P.Val"]
p_late <- results_progression["IGSF6", "adj.P.Val"]
p_drastic <- results_drastic["IGSF6", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["IGSF6", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_IGSF6 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Igsf6") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_IGSF6.pdf", plot = violin_IGSF6, width = 6, height = 6, useDingbats = FALSE)

#ADAMDEC1
p_early <- results_onset["ADAMDEC1", "adj.P.Val"]
p_late <- results_progression["ADAMDEC1", "adj.P.Val"]
p_drastic <- results_drastic["ADAMDEC1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["ADAMDEC1", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_ADAMDEC1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Adamdec1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_ADAMDEC1.pdf", plot = violin_ADAMDEC1, width = 6, height = 6, useDingbats = FALSE)

#DOWN TFs

#KLK1
p_early <- results_onset["KLK1", "adj.P.Val"]
p_late <- results_progression["KLK1", "adj.P.Val"]
p_drastic <- results_drastic["KLK1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["KLK1", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_KLK1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Klk1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_KLK1.pdf", plot = violin_KLK1, width = 6, height = 6, useDingbats = FALSE)

#Calml5
p_early <- results_onset["CALML5", "adj.P.Val"]
p_late <- results_progression["CALML5", "adj.P.Val"]
p_drastic <- results_drastic["CALML5", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["CALML5", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_CALML5 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Calml5") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_CALML5.pdf", plot = violin_CALML5, width = 6, height = 6, useDingbats = FALSE)

#METRN
p_early <- results_onset["METRN", "adj.P.Val"]
p_late <- results_progression["METRN", "adj.P.Val"]
p_drastic <- results_drastic["METRN", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["METRN", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_METRN <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Metrn") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                      plot.title.position = "plot")
ggsave("output/06_merged_output/violin_METRN.pdf", plot = violin_METRN, width = 6, height = 6, useDingbats = FALSE)

#ITLN1
p_early <- results_onset["ITLN1", "adj.P.Val"]
p_late <- results_progression["ITLN1", "adj.P.Val"]
p_drastic <- results_drastic["ITLN1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["ITLN1", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_ITLN1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Itln1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_ITLN1.pdf", plot = violin_ITLN1, width = 6, height = 6, useDingbats = FALSE)

#TAC1
p_early <- results_onset["TAC1", "adj.P.Val"]
p_late <- results_progression["TAC1", "adj.P.Val"]
p_drastic <- results_drastic["TAC1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["TAC1", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_TAC1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Tac1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_TAC1.pdf", plot = violin_TAC1, width = 6, height = 6, useDingbats = FALSE)

#MSMB
p_early <- results_onset["MSMB", "adj.P.Val"]
p_late <- results_progression["MSMB", "adj.P.Val"]
p_drastic <- results_drastic["MSMB", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

top_deg <- as.data.frame(expr_batchcorrected["MSMB", ])
colnames(top_deg)[1] = "expression"
top_deg$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(top_deg$expression)

violin_MSMB <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Msmb") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                        plot.title.position = "plot")
ggsave("output/06_merged_output/violin_MSMB.pdf", plot = violin_MSMB, width = 6, height = 6, useDingbats = FALSE)

# Export results for CIBERSORTx -------------------------------------------

#Create the matrix and replace probe IDs with Gene Symbols
cibersort_matrix <- expr_batchcorrected
cibersort_linear <- 2^cibersort_matrix
clean_symbols <- rownames(cibersort_linear)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear) <- clean_symbols

write.table(cibersort_linear, file = "output/06_merged_output/merged2_mixture_combat.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)                          


expr_Non_SjD <- expr_batchcorrected[, condition == "Non_SjD", drop = FALSE]
cibersort_matrix_Non_SjD <- expr_Non_SjD
cibersort_linear_Non_SjD <- 2^cibersort_matrix_Non_SjD
clean_symbols <- rownames(cibersort_linear_Non_SjD)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear_Non_SjD) <- clean_symbols

write.table(cibersort_linear_Non_SjD, file = "output/06_merged_output/Non_SjD_merged2_mixture.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)                          


expr_sjd <- expr_batchcorrected[, condition == "SjD", drop = FALSE]
cibersort_matrix_sjd <- expr_sjd
cibersort_linear_sjd <- 2^cibersort_matrix_sjd
clean_symbols <- rownames(cibersort_linear_sjd)
clean_symbols <- gsub("['\"]", "", clean_symbols)
rownames(cibersort_linear_sjd) <- clean_symbols

write.table(cibersort_linear_sjd, file = "output/06_merged_output/sjd_merged2_mixture.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)   




# Alternative visualizations--------------------

#Description: Visualizes Leading Edge Analysis by CNET, AI was implemented to optimize the plot

#Constructs the list of edges for the connected graph
edge_list <- gene_freq_merged2_broad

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

ggsave("output/06_merged_output/merged2_fr_leadingedge_graph.pdf", plot = fr_graph, width = 8, height = 6, useDingbats = FALSE)

#visualize the GSEA plots of all enriched hallmark pathways using GSEAplot2
full_gsea_plot <- gseaplot2(gsea_res, geneSetID=(1:(length(all_gene_symbols))), 
                            base_size = 9, title = "Overlayed GSEA Plots of Enriched Hallmark Pathways")

#since GSEAplot2 is 3 plots stitched together, fixing the legend requires modifying
#one in particular. Theme() doesn't work on the full one
full_gsea_plot[[1]] <- full_gsea_plot[[1]] + theme(legend.position = "right", 
                                                   legend.text = element_text(size = 5))

ggsave("output/06_merged_output/merged2_gsea_fullgseaplot.pdf", plot = full_gsea_plot, width = 8, height = 6, useDingbats = FALSE)

# old code ----------------------------------------------------------------

# gene_updn_onset <- bitr(unique(results_onset$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db) 
# gene_updn_progression <- bitr(unique(results_progression$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db)
# gene_updn_drastic <- bitr(unique(results_drastic$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db)
# gene_updn_broad <- bitr(unique(results_broad$SYMBOL), fromType = "SYMBOL", toType = c( "ENTREZID"), OrgDb = org.Hs.eg.db)
# 
# DEG_updn_onset <- merge(results_onset, gene_updn_onset,by.y='SYMBOL',by.x='SYMBOL') 
# DEG_updn_progression <- merge(results_progression, gene_updn_progression,by.y='SYMBOL',by.x='SYMBOL') 
# DEG_updn_drastic <- merge(results_drastic, gene_updn_drastic,by.y='SYMBOL',by.x='SYMBOL') 
# DEG_updn_broad <- merge(results_broad, gene_updn_broad,by.y='SYMBOL',by.x='SYMBOL') 
# 
# #create ranked list (gemini helped adapt this to my data)
# DEG_updn_onset <- DEG_updn_onset %>% group_by(ENTREZID) %>% filter(abs(t) == max(abs(t))) %>% dplyr::slice(1) %>% ungroup()
# DEG_updn_progression <- DEG_updn_progression %>% group_by(ENTREZID) %>% filter(abs(t) == max(abs(t))) %>% dplyr::slice(1) %>% ungroup()
# DEG_updn_drastic <- DEG_updn_drastic %>% group_by(ENTREZID) %>% filter(abs(t) == max(abs(t))) %>% dplyr::slice(1) %>% ungroup()
# DEG_updn_broad <- DEG_updn_broad %>% group_by(ENTREZID) %>% filter(abs(t) == max(abs(t))) %>% dplyr::slice(1) %>% ungroup()
# 
# #pull t statistics from the ranked list
# ranked_genes_onset <- DEG_updn_onset$t
# ranked_genes_progression <- DEG_updn_progression$t
# ranked_genes_drastic <- DEG_updn_drastic$t
# ranked_genes_broad <- DEG_updn_broad$t
# 
# #assign the numeric to the entrez ids of each t stat
# names(ranked_genes_onset) <- DEG_updn_onset$ENTREZID
# names(ranked_genes_progression) <- DEG_updn_progression$ENTREZID
# names(ranked_genes_drastic) <- DEG_updn_drastic$ENTREZID
# names(ranked_genes_broad) <- DEG_updn_broad$ENTREZID
# 
# #I believe it is already sorted by this point, but ensure the lists are sorted by t stat decreasing
# ranked_genes_onset <- sort(ranked_genes_onset, decreasing = TRUE)
# ranked_genes_progression <- sort(ranked_genes_progression, decreasing = TRUE)
# ranked_genes_drastic <- sort(ranked_genes_drastic, decreasing = TRUE)
# ranked_genes_broad <- sort(ranked_genes_broad, decreasing = TRUE)
# 
# #create the hallmark pathway map
# m_t2g <- msigdbr(species = "Homo sapiens", category = "H")[, c("gs_name", "entrez_gene")]
# 
# #set the seed for GSEA to ensure reproducibility
# set.seed(1234)
# 
# #runs gsea with ranked gene list against hallmark human pathways
# gsea_res_onset <- GSEA(geneList = ranked_genes_onset, TERM2GENE = m_t2g)
# gsea_res_progression <- GSEA(geneList = ranked_genes_progression, TERM2GENE = m_t2g)
# gsea_res_drastic <- GSEA(geneList = ranked_genes_drastic, TERM2GENE = m_t2g)
# gsea_res_broad <- GSEA(geneList = ranked_genes_broad, TERM2GENE = m_t2g)
# 
# #Convert the GSEA results into a clean new data frame
# gsea_res_onset_df <- as.data.frame(gsea_res_onset)
# gsea_res_progression_df <- as.data.frame(gsea_res_progression)
# gsea_res_drastic_df <- as.data.frame(gsea_res_drastic)
# gsea_res_broad_df <- as.data.frame(gsea_res_broad)



# #Map all leading edge lists to symbols in one go
# all_gene_symbols_onset <- lapply(all_leading_edges_onset, function(genes){AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = "ENTREZID")})
# all_gene_symbols_progression <- lapply(all_leading_edges_progression, function(genes){AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = "ENTREZID")})
# all_gene_symbols_drastic <- lapply(all_leading_edges_drastic, function(genes){AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = "ENTREZID")})
# all_gene_symbols_broad <- lapply(all_leading_edges_broad, function(genes){AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = "ENTREZID")})
# 
# #Flatten the list into a single long-format data frame
# final_symbol_table_onset <- bind_rows(all_gene_symbols_onset, .id = "Pathway")
# final_symbol_table_progression <- bind_rows(all_gene_symbols_progression, .id = "Pathway")
# final_symbol_table_drastic <- bind_rows(all_gene_symbols_drastic, .id = "Pathway")
# final_symbol_table_broad <- bind_rows(all_gene_symbols_broad, .id = "Pathway")

# #Convert to data frame with Entrez IDs as a column
# gene_freq_onset_df <- data.frame(ENTREZID = names(gene_freq_onset),pathway_count = as.integer(gene_freq_onset))
# gene_freq_progression_df <- data.frame(ENTREZID = names(gene_freq_progression),pathway_count = as.integer(gene_freq_progression))
# gene_freq_drastic_df <- data.frame(ENTREZID = names(gene_freq_drastic),pathway_count = as.integer(gene_freq_drastic))
# gene_freq_broad_df <- data.frame(ENTREZID = names(gene_freq_broad),pathway_count = as.integer(gene_freq_broad))
# 
# # Map EntrezIDs to gene symbols using org.Hs.eg.db 
# gene_freq_anno_onset <- AnnotationDbi::select(org.Hs.eg.db, keys = gene_freq_onset_df$ENTREZID, columns = c("SYMBOL", "GENENAME"), keytype = "ENTREZID")
# gene_freq_anno_progression <- AnnotationDbi::select(org.Hs.eg.db, keys = gene_freq_progression_df$ENTREZID, columns = c("SYMBOL", "GENENAME"), keytype = "ENTREZID")
# gene_freq_anno_drastic <- AnnotationDbi::select(org.Hs.eg.db, keys = gene_freq_drastic_df$ENTREZID, columns = c("SYMBOL", "GENENAME"), keytype = "ENTREZID")
# gene_freq_anno_broad <- AnnotationDbi::select(org.Hs.eg.db, keys = gene_freq_broad_df$ENTREZID, columns = c("SYMBOL", "GENENAME"), keytype = "ENTREZID")
# 
# # Merge symbol back with frequency counts
# gene_freq_merged2_onset <- merge(gene_freq_onset_df, gene_freq_anno_onset, by = "ENTREZID")
# gene_freq_merged2_progression <- merge(gene_freq_progression_df, gene_freq_anno_progression, by = "ENTREZID")
# gene_freq_merged2_drastic <- merge(gene_freq_drastic_df, gene_freq_anno_drastic, by = "ENTREZID")
# gene_freq_merged2_broad <- merge(gene_freq_broad_df, gene_freq_anno_broad, by = "ENTREZID")

# # Sort by pathway count so most shared genes are at top
# gene_freq_merged2_onset <- gene_freq_merged2_onset[order(-gene_freq_merged2_onset$pathway_count), ]
# gene_freq_merged2_progression <- gene_freq_merged2_progression[order(-gene_freq_merged2_progression$pathway_count), ]
# gene_freq_merged2_drastic <- gene_freq_merged2_drastic[order(-gene_freq_merged2_drastic$pathway_count), ]
# gene_freq_merged2_broad <- gene_freq_merged2_broad[order(-gene_freq_merged2_broad$pathway_count), ]
# 
# # Iterate over EntrezID values directly, not names of the column
# pathway_membership_onset <- sapply(gene_freq_merged2_onset$ENTREZID, function(gene) {pathways <- names(Filter(function(x) gene %in% x, all_leading_edges_onset))
# paste(pathways, collapse = "; ")
# })
# pathway_membership_progression <- sapply(gene_freq_merged2_progression$ENTREZID, function(gene) {pathways <- names(Filter(function(x) gene %in% x, all_leading_edges_progression))
# paste(pathways, collapse = "; ")
# })
# pathway_membership_drastic <- sapply(gene_freq_merged2_drastic$ENTREZID, function(gene) {pathways <- names(Filter(function(x) gene %in% x, all_leading_edges_drastic))
# paste(pathways, collapse = "; ")
# })
# pathway_membership_broad <- sapply(gene_freq_merged2_broad$ENTREZID, function(gene) {pathways <- names(Filter(function(x) gene %in% x, all_leading_edges_broad))
# paste(pathways, collapse = "; ")
# })
# 
# # Now assign it
# gene_freq_merged2_onset$pathways <- pathway_membership_onset
# gene_freq_merged2_progression$pathways <- pathway_membership_progression
# gene_freq_merged2_drastic$pathways <- pathway_membership_drastic
# gene_freq_merged2_broad$pathways <- pathway_membership_broad

