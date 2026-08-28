# -------------------------------------------------------------------------
#Title: Analysis of merged SjD vs Non_SjD Microarray dataset
#Author: Oliver Kim
#R version: 4.5.1
#Description: Program that takes in processed SjD dataset dataframes from scripts prior, merges them, and performs
#             downstream processing such as batch correction, differential expression analysis, and plotting

# Dependencies ------------------------------------------------------------

source("scripts/00_libraries.R")

#load rds objects from individual GSE prefiltering outputs (Scripts 01-04)
anno_final_clariom <- readRDS("data_intermediate/01_anno_final_clariomd.rds")
anno_final_gse23117 <- readRDS("data_intermediate/02_anno_final_gse23117.rds")
anno_final_gse40568 <- readRDS("data_intermediate/03_anno_final_gse40568.rds")
anno_final_gse80805 <- readRDS("data_intermediate/04_anno_final_gse80805.rds")
anno_final_gse127952 <- readRDS("data_intermediate/05_anno_final_gse127952.rds")

# Merge the datasets ------------------------------------------------------

#extract log2 expression matrices for each platform with Symbols
#data was prefiltered in part to reduce unexpected behavior at this step
expr_clariom <- exprs(anno_final_clariom)
rownames(expr_clariom) <- fData(anno_final_clariom)$SYMBOL

expr_gse23117 <- exprs(anno_final_gse23117)
rownames(expr_gse23117) <- fData(anno_final_gse23117)$SYMBOL

expr_gse40568 <- exprs(anno_final_gse40568)
rownames(expr_gse40568) <- fData(anno_final_gse40568)$SYMBOL

expr_gse80805 <- exprs(anno_final_gse80805)
rownames(expr_gse80805) <- fData(anno_final_gse80805)$SYMBOL

expr_gse127952 <- exprs(anno_final_gse127952)
rownames(expr_gse127952) <- fData(anno_final_gse127952)$SYMBOL

#identify the common genes shared between them
common_genes <- intersect(intersect(intersect(intersect(rownames(expr_clariom), rownames(expr_gse23117)),rownames(expr_gse40568)), rownames(expr_gse80805)), rownames(expr_gse127952))

#subset each platform with only intersecting genes
expr_clariom_sub <- expr_clariom[common_genes, ]
expr_gse23117_sub <- expr_gse23117[common_genes, ]
expr_gse40568_sub <- expr_gse40568[common_genes, ]
expr_gse80805_sub <- expr_gse80805[common_genes, ]
expr_gse127952_sub <- expr_gse127952[common_genes, ]

#merge the datasets. They are all in the right order because of the common genes intersect function
expr_combined <- cbind(expr_clariom_sub, expr_gse23117_sub, expr_gse40568_sub, expr_gse80805_sub, expr_gse127952_sub)

#relabel samples for clean visualization downstream
sample_names_clean <- c("ClariomD_Healthy1", "ClariomD_Healthy2", "ClariomD_Healthy3", "ClariomD_Healthy4",
                        "ClariomD_Healthy5", "ClariomD_Healthy6", "ClariomD_SjD1", "ClariomD_SjD2", 
                        "ClariomD_SjD3", "ClariomD_SjD4", "ClariomD_SjD5", "ClariomD_SjD6", 
                        "GSM569477", "GSM569473", "GSM569474", "GSM569475", "GSM569476", "GSM569478",
                        "GSM569479", "GSM569480", "GSM569481", "GSM569482", "GSM569484", "GSM569485",
                        "GSM569471", "GSM569472", "GSM569483",
                        "GSM1389608", "GSM1389609", "GSM1389610", "GSM1389611", "GSM1389612","GSM1389618", "GSM1389619", "GSM1389620",
                        "GSM2137747", "GSM2137748","GSM2137749","GSM2137750",
                        "GSM3657186", "GSM3657187", "GSM3657188", "GSM3657189", "GSM3657190", "GSM3657191","GSM3657192", "GSM3657193", 
                        "GSM3657194", "GSM3657195", "GSM3657196", "GSM3657197", "GSM3657198", "GSM3657199")
#rename the columns
colnames(expr_combined) <- sample_names_clean

# Set up and run limma comparisons ----------------------------------------

#define the batches for comBat and limma covariate correction
batch <- c(rep("clariomd", ncol(expr_clariom_sub)),
           rep("gse23117", ncol(expr_gse23117_sub)),
           rep("gse40568", ncol(expr_gse40568_sub)),
           rep("gse80805", ncol(expr_gse80805_sub)),
           rep("gse127952", ncol(expr_gse127952_sub)))

#the ordering of the vector simply follows the order of the merged2 matrix
condition <- c(rep("Non_SjD", 6), 
               rep("Lower_Severity", 6), 
               rep("Non_SjD", 5), 
               rep("Lower_Severity", 7),
               rep("Higher_Severity", 3),
               rep("Lower_Severity", 1),
               rep("Higher_Severity", 1),
               rep("Lower_Severity", 3),
               rep("Non_SjD", 3),
               rep("Lower_Severity", 1),
               rep("Higher_Severity", 1),
               rep("Non_SjD", 2),
               rep("Lower_Severity", 7), 
               rep("Higher_Severity", 1),
               rep("Non_SjD", 6))
saveRDS(condition, file = "data_intermediate/06_condition_vector.rds")

#for full scale analysis, the conditions remain the same other than merging the SjD subgroups
broader_condition <- c(rep("Non_SjD", 6), 
                       rep("SjD", 6), 
                       rep("Non_SjD", 5), 
                       rep("SjD", 7),
                       rep("SjD", 3),
                       rep("SjD", 5),
                       rep("Non_SjD", 3),
                       rep("SjD", 2),
                       rep("Non_SjD", 2),
                       rep("SjD", 7), 
                       rep("SjD", 1),
                       rep("Non_SjD", 6))
saveRDS(broader_condition, file = "data_intermediate/06_broader_condition_vector.rds")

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
results_LowervsNon <- topTable(datafit, coef = "Lower_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")
results_HighervsLower <- topTable(datafit, coef = "Higher_Severity_vs_Lower_Severity", number = Inf, adjust.method = "BH")
results_HighervsNon <- topTable(datafit, coef = "Higher_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")
results_SjDvsNon <- topTable(broader_datafit, coef = "SjD_vs_Non_SjD", number = Inf, adjust.method = "BH")

write.csv(results_LowervsNon, "output/06_merged_output/DEGs_LowervsNon.csv", row.names = TRUE)
write.csv(results_HighervsLower, "output/06_merged_output/DEGs_HighervsLower.csv", row.names = TRUE)
write.csv(results_HighervsNon, "output/06_merged_output/DEGs_HighervsNon.csv", row.names = TRUE)
write.csv(results_SjDvsNon, "output/06_merged_output/DEGs_SjDvsNon.csv", row.names = TRUE)

results_LowervsNon$SYMBOL <- rownames(results_LowervsNon)
results_HighervsLower$SYMBOL <- rownames(results_HighervsLower)
results_HighervsNon$SYMBOL <- rownames(results_HighervsNon)
results_SjDvsNon$SYMBOL <- rownames(results_SjDvsNon)

saveRDS(results_LowervsNon, file = "data_intermediate/06_results_LowervsNon.rds")
saveRDS(results_HighervsLower, file = "data_intermediate/06_results_HighervsLower.rds")
saveRDS(results_HighervsNon, file = "data_intermediate/06_results_HighervsNon.rds")
saveRDS(results_SjDvsNon, file = "data_intermediate/06_results_SjDvsNon.rds")
# volcano plots -----------------------------------------------------------

#broader results
results_SjDvsNon <- results_SjDvsNon %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_SjDvsNon$Expression <- factor(results_SjDvsNon$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_broad <- ggplot(data = results_SjDvsNon, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_broad.pdf", plot = volcano_broad, width = 8, height = 6, useDingbats = FALSE)

sum(results_SjDvsNon$Expression == "Up", na.rm = TRUE)
sum(results_SjDvsNon$Expression == "Down", na.rm = TRUE)

#Lower vs Non results
results_LowervsNon <- results_LowervsNon %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_LowervsNon$Expression <- factor(results_LowervsNon$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_LowervsNon <- ggplot(data = results_LowervsNon, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_LowervsNon.pdf", plot = volcano_LowervsNon, width = 8, height = 6, useDingbats = FALSE)

sum(results_LowervsNon$Expression == "Up", na.rm = TRUE)
sum(results_LowervsNon$Expression == "Down", na.rm = TRUE)

#Higher vs Lower results
results_HighervsLower <- results_HighervsLower %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_HighervsLower$Expression <- factor(results_HighervsLower$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_HighervsLower <- ggplot(data = results_HighervsLower, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_HighervsLower.pdf", plot = volcano_HighervsLower, width = 8, height = 6, useDingbats = FALSE)

sum(results_HighervsLower$Expression == "Up", na.rm = TRUE)
sum(results_HighervsLower$Expression == "Down", na.rm = TRUE)

#HighervsNon results
results_HighervsNon <- results_HighervsNon %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_HighervsNon$Expression <- factor(results_HighervsNon$Expression, 
                                         levels = c("Up", "Down", "Not Significant"))
volcano_HighervsNon <- ggplot(data = results_HighervsNon, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 

ggsave("output/06_merged_output/volcano_HighervsNon.pdf", plot = volcano_HighervsNon, width = 8, height = 6, useDingbats = FALSE)

sum(results_HighervsNon$Expression == "Up", na.rm = TRUE)
sum(results_HighervsNon$Expression == "Down", na.rm = TRUE)

# Run GSEA ----------------------------------------------------------------

#make lists of all results t statistic and symbol
ranked_genes_LowervsNon <- setNames(results_LowervsNon$t, results_LowervsNon$SYMBOL)
ranked_genes_HighervsLower <- setNames(results_HighervsLower$t, results_HighervsLower$SYMBOL)
ranked_genes_HighervsNon <- setNames(results_HighervsNon$t, results_HighervsNon$SYMBOL)
ranked_genes_broad <- setNames(results_SjDvsNon$t, results_SjDvsNon$SYMBOL)

#sort the lists by t statistic
ranked_genes_LowervsNon <- sort(ranked_genes_LowervsNon, decreasing = TRUE)
ranked_genes_HighervsLower <- sort(ranked_genes_HighervsLower, decreasing = TRUE)
ranked_genes_HighervsNon <- sort(ranked_genes_HighervsNon, decreasing = TRUE)
ranked_genes_broad <- sort(ranked_genes_broad, decreasing = TRUE)

#set seed and database for GSEA
set.seed(1234)
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

#run GSEA with ranked gene list against hallmark human pathways
gsea_res_LowervsNon <- GSEA(geneList = ranked_genes_LowervsNon, TERM2GENE = m_t2g, eps = 0)
gsea_res_HighervsLower <- GSEA(geneList = ranked_genes_HighervsLower, TERM2GENE = m_t2g, eps = 0)
gsea_res_HighervsNon <- GSEA(geneList = ranked_genes_HighervsNon, TERM2GENE = m_t2g, eps = 0)
gsea_res_broad <- GSEA(geneList = ranked_genes_broad, TERM2GENE = m_t2g, eps = 0)

# leading edges -----------------------------------------------------------

#first convert the GSEA results into a clean new data frame
gsea_res_LowervsNon_df <- as.data.frame(gsea_res_LowervsNon)
gsea_res_HighervsLower_df <- as.data.frame(gsea_res_HighervsLower)
gsea_res_HighervsNon_df <- as.data.frame(gsea_res_HighervsNon)
gsea_res_broad_df <- as.data.frame(gsea_res_broad)

#create a list where each element is the hallmark pathway name and its core enriched genes
leading_edges_LowervsNon <- setNames(lapply(gsea_res_LowervsNon_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_LowervsNon_df$Description)
leading_edges_HighervsLower <- setNames(lapply(gsea_res_HighervsLower_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_HighervsLower_df$Description)
leading_edges_HighervsNon <- setNames(lapply(gsea_res_HighervsNon_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_HighervsNon_df$Description)
leading_edges_broad <- setNames(lapply(gsea_res_broad_df$core_enrichment, function(x) unlist(strsplit(x, "/"))),gsea_res_broad_df$Description)

#count frequency across pathways
gene_freq_LowervsNon <- sort(table(unlist(leading_edges_LowervsNon)), decreasing = TRUE)
gene_freq_HighervsLower <- sort(table(unlist(leading_edges_HighervsLower)), decreasing = TRUE)
gene_freq_HighervsNon <- sort(table(unlist(leading_edges_HighervsNon)), decreasing = TRUE)
gene_freq_broad <- sort(table(unlist(leading_edges_broad)), decreasing = TRUE)

#make a dataframe of count frequencies
gene_freq_LowervsNon_df <- data.frame(SYMBOL = names(gene_freq_LowervsNon), pathway_count = as.integer(gene_freq_LowervsNon), stringsAsFactors = FALSE)
gene_freq_HighervsLower_df <- data.frame(SYMBOL = names(gene_freq_HighervsLower), pathway_count = as.integer(gene_freq_HighervsLower), stringsAsFactors = FALSE)
gene_freq_HighervsNon_df <- data.frame(SYMBOL = names(gene_freq_HighervsNon), pathway_count = as.integer(gene_freq_HighervsNon), stringsAsFactors = FALSE)
gene_freq_broad_df <- data.frame(SYMBOL = names(gene_freq_broad), pathway_count = as.integer(gene_freq_broad), stringsAsFactors = FALSE)

#attach pathways membership string to each gene
gene_freq_LowervsNon_df$pathways <- sapply(gene_freq_LowervsNon_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_LowervsNon))
  paste(pathways, collapse = "; ")})

gene_freq_HighervsLower_df$pathways <- sapply(gene_freq_HighervsLower_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_HighervsLower))
  paste(pathways, collapse = "; ")})

gene_freq_HighervsNon_df$pathways <- sapply(gene_freq_HighervsNon_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_HighervsNon))
  paste(pathways, collapse = "; ")})

gene_freq_broad_df$pathways <- sapply(gene_freq_broad_df$SYMBOL, function(gene){pathways <- names(Filter(function(x) gene %in% x, leading_edges_broad))
  paste(pathways, collapse = "; ")})

# GSEA figure plots -------------------------------------------------------

#Make GSEA results into dotplots

#visualize the hallmark enriched pathways by gene ratio using dotplot function
merged2_LowervsNon_gsea_dotplot <- enrichplot::dotplot(gsea_res_LowervsNon, showCategory = nrow(gsea_res_LowervsNon@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_LowervsNon_gsea_dotplot.pdf", plot = merged2_LowervsNon_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

merged2_HighervsLower_gsea_dotplot <- enrichplot::dotplot(gsea_res_HighervsLower, showCategory =  nrow(gsea_res_HighervsLower@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_HighervsLower_gsea_dotplot.pdf", plot = merged2_HighervsLower_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

merged2_HighervsNon_gsea_dotplot <- enrichplot::dotplot(gsea_res_HighervsNon, showCategory =  nrow(gsea_res_HighervsNon@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_HighervsNon_gsea_dotplot.pdf", plot = merged2_HighervsNon_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

merged2_broad_gsea_dotplot <- enrichplot::dotplot(gsea_res_broad, showCategory =  nrow(gsea_res_broad@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_broad_gsea_dotplot.pdf", plot = merged2_broad_gsea_dotplot, width = 8, height = 6, useDingbats = FALSE)

#Make GSEA results into ridgeplots

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
merged2_LowervsNon_gsea_ridgeplot <- ridgeplot(gsea_res_LowervsNon) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_LowervsNon_gsea_ridgeplot.pdf", plot = merged2_LowervsNon_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

merged2_HighervsLower_gsea_ridgeplot <- ridgeplot(gsea_res_HighervsLower) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_HighervsLower_gsea_ridgeplot.pdf", plot = merged2_HighervsLower_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

merged2_HighervsNon_gsea_ridgeplot <- ridgeplot(gsea_res_HighervsNon) + 
  labs(x = "LogFC", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged2_HighervsNon_gsea_ridgeplot.pdf", plot = merged2_HighervsNon_gsea_ridgeplot, width = 8, height = 6, useDingbats = FALSE)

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

saveRDS(expr_batchcorrected, "data_intermediate/06_expr_batchcorrected")

# PCA/clustering with focus score labels ----------------------------------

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

# Unsupervised Clustering Heatmap -----------------------------------------

#all heatmap color annotation guides for plots
anno_colors_full <- list(Condition = c(Higher_Severity = "#BD0026", Lower_Severity = "#FD8D3C", Non_SjD = "#3182bd"))
anno_colors_noLower <- list(Condition = c(Higher_Severity = "#BD0026", Non_SjD = "#3182bd"))
anno_colors_noNon <- list(Condition = c(Higher_Severity = "#BD0026", Lower_Severity = "#FD8D3C"))
anno_colors_noHigher <- list(Condition = c(Lower_Severity = "#FD8D3C", Non_SjD = "#3182bd"))
anno_colors_broad <- list(Condition = c(SjD = "#E31A1C", Non_SjD = "#3182bd"))

#all heatmap condition exclusions for pairwise plots
condition_noHigher <- condition[!condition %in% c("Higher_Severity")]
condition_noNon <- condition[!condition %in% c("Non_SjD")]
condition_noLower <- condition[!condition %in% c("Lower_Severity")]

#calcuHigher variance for each gene and pick the top 1000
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

#Broad upreguHigherd genes

#filter and sort degs
sorted_by_fc <- results_SjDvsNon[order(-results_SjDvsNon$logFC), ]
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
sorted_by_fc <- results_SjDvsNon[order(results_SjDvsNon$logFC), ]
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

#LowervsNon downregulated genes

#filter and sort degs
sorted_by_fc <- results_LowervsNon[order(results_LowervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

#remove columns not applicable and order
top_genes_heatmap_noHigher <- top_genes_heatmap[, condition != "Higher_Severity"]
sortedtopheatmap <- top_genes_heatmap_noHigher[, order(condition_noHigher == "Lower_Severity")]
anno_data <- data.frame(Condition = condition_noHigher, row.names = colnames(top_genes_heatmap_noHigher))

degheatmap_LowervsNondn <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       show_colnames = FALSE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_noHigher,
                       filename = "output/06_merged_output/dn_LowervsNon_heatmap.pdf",
                       width = 8,
                       height = 6)

#LowervsNon upregulated genes 

sorted_by_fc <- results_LowervsNon[order(-results_LowervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noHigher <- top_genes_heatmap[, condition != "Higher_Severity"]
sortedtopheatmap <- top_genes_heatmap_noHigher[, order(condition_noHigher == "Lower_Severity")]
anno_data <- data.frame(Condition = condition_noHigher, row.names = colnames(top_genes_heatmap_noHigher))

degheatmap_LowervsNonup <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_data,
                               annotation_colors = anno_colors_noHigher,
                               filename = "output/06_merged_output/up_LowervsNon_heatmap.pdf",
                               width = 8,
                               height = 6)

#HighervsLower downregulated genes

sorted_by_fc <- results_HighervsLower[order(results_HighervsLower$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noNon <- top_genes_heatmap[, condition != "Non_SjD"]
sortedtopheatmap <- top_genes_heatmap_noNon[, order(condition_noNon == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noNon, row.names = colnames(top_genes_heatmap_noNon))

degheatmap_HighervsLowerdn <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                              show_colnames = FALSE,
                               annotation_col = anno_data,
                              annotation_colors = anno_colors_noNon,
                               filename = "output/06_merged_output/dn_HighervsLower_heatmap.pdf",
                               width = 8,
                               height = 6)

#HighervsLower upregulated genes

sorted_by_fc <- results_HighervsLower[order(-results_HighervsLower$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noNon <- top_genes_heatmap[, condition != "Non_SjD"]
sortedtopheatmap <- top_genes_heatmap_noNon[, order(condition_noNon == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noNon, row.names = colnames(top_genes_heatmap_noNon))

degheatmap_HighervsLowerup <- pheatmap(sortedtopheatmap, 
                              scale = "row", 
                              clustering_method = "ward.D2", 
                              cluster_cols = FALSE,
                              cluster_rows = TRUE,
                              show_rownames = TRUE,
                              show_colnames = FALSE,
                              annotation_col = anno_data,
                              annotation_colors = anno_colors_noNon,
                              filename = "output/06_merged_output/up_HighervsLower_heatmap.pdf",
                              width = 8,
                              height = 6)

#HighervsNon downregulated genes

#filter and sort degs
sorted_by_fc <- results_HighervsNon[order(results_HighervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

#remove columns not applicable and order
top_genes_heatmap_noHigher <- top_genes_heatmap[, condition != "Lower_Severity"]
sortedtopheatmap <- top_genes_heatmap_noHigher[, order(condition_noLower == "Higher_Severity")]

anno_col <- data.frame(Condition = condition_noLower, row.names = colnames(top_genes_heatmap_noHigher))

degheatmap_HighervsNondn <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_col,
                               annotation_colors = anno_colors_noLower,
                               filename = "output/06_merged_output/dn_HighervsNon_heatmap.pdf",
                               width = 8,
                               height = 6)

#HighervsNon upregulated genes 

sorted_by_fc <- results_HighervsNon[order(-results_HighervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noHigher <- top_genes_heatmap[, condition != "Lower_Severity"]
sortedtopheatmap <- top_genes_heatmap_noHigher[, order(condition_noLower == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noLower, row.names = colnames(top_genes_heatmap_noHigher))

degheatmap_HighervsNonup <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_data,
                               annotation_colors = anno_colors_noLower,
                               filename = "output/06_merged_output/up_HighervsNon_heatmap.pdf",
                               width = 8,
                               height = 6)



# Over representation Analysis ---------------------------------------------

#HighervsLower upregulated

#redundant sorting code, per above
sorted_by_fc <- results_HighervsLower[order(-results_HighervsLower$logFC), ]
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
ggsave("output/06_merged_output/merged2_ora_HighervsLowerup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

#make cnet plot
edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_HighervsLowerup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#HighervsLower downregulated

sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_HighervsLowerdn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_HighervsLowerdn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#LowervsNon upregulated

sorted_by_fc <- results_LowervsNon[order(-results_LowervsNon$logFC), ]
significant_results2 <- subset(sorted_by_fc, adj.P.Val < 0.05)
geneList <- sorted_by_fc$logFC
names(geneList) <- rownames(sorted_by_fc)
geneList <- sort(geneList, decreasing = TRUE)

sig_up = subset(significant_results2, logFC > 0)
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_LowervsNonup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_LowervsNonup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#LowervsNon downregulated

#Performs ORA
sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_LowervsNondn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

# CNET commented out as ORA LowervsNon dn is empty, throws error
# edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
# connectplot <- cnetplot(edox, foldChange=geneList)
# ggsave("output/06_merged_output/merged2_cnetplot_LowervsNondn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)

#broad upregulated 

sorted_by_fc <- results_SjDvsNon[order(-results_SjDvsNon$logFC), ]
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

#HighervsNon downregulated 
sorted_by_fc <- results_HighervsNon[order(results_HighervsNon$logFC), ]
significant_results2 <- subset(sorted_by_fc, adj.P.Val < 0.05)
geneList <- sorted_by_fc$logFC
names(geneList) <- rownames(sorted_by_fc)
geneList <- sort(geneList, decreasing = TRUE)

sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_HighervsNondn_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_HighervsNondn.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)



sig_up = subset(significant_results2, logFC > 0)
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged2_ora_HighervsNonup_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged2_cnetplot_HighervsNonup.pdf", plot = connectplot, width = 12, height = 6, useDingbats = FALSE)


# Violin plots (Would be better served by a looping function but currently still in flux) ------------------------------------------------------------

#For now I will just make the top 3 hits for each per the viper stuff

#Cxcl9
p_LowervsNon <- results_LowervsNon["CXCL9", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["CXCL9", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["CXCL9", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["IFI44L", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["IFI44L", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["IFI44L", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["IFI44", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["IFI44", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["IFI44", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["CCL18", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["CCL18", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["CCL18", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["IGSF6", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["IGSF6", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["IGSF6", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["ADAMDEC1", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["ADAMDEC1", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["ADAMDEC1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["KLK1", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["KLK1", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["KLK1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["CALML5", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["CALML5", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["CALML5", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["METRN", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["METRN", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["METRN", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["ITLN1", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["ITLN1", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["ITLN1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["TAC1", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["TAC1", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["TAC1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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
p_LowervsNon <- results_LowervsNon["MSMB", "adj.P.Val"]
p_HighervsLower <- results_HighervsLower["MSMB", "adj.P.Val"]
p_HighervsNon <- results_HighervsNon["MSMB", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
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

