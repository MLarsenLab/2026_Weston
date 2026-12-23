# -------------------------------------------------------------------------
#Title: Analysis of merged SjD vs Non_SjD Microarray dataset
#Author: Oliver Kim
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
                        "GSM569471", "GSM569472", "GSM569473", "GSM569474", "GSM569475", "GSM569476", 
                        "GSM569477", "GSM569478", "GSM569479", "GSM569480", "GSM569481", "GSM569482",
                        "GSM569483", "GSM569484", "GSM569485",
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

#the ordering of the vector simply follows the order of the merged matrix
condition <- c(rep("Non_SjD", 6), #Our ClariomD Data
               rep("Lower_Severity", 6), 
               rep("Higher_Severity", 2), #GSE23117
               rep("Non_SjD", 5),
               rep("Lower_Severity", 5),
               rep("Higher_Severity", 1),
               rep("Lower_Severity", 2),
               rep("Lower_Severity", 1), #GSE40568
               rep("Higher_Severity", 1),
               rep("Lower_Severity", 3),
               rep("Non_SjD", 3), 
               rep("Lower_Severity", 1), #GSE80805
               rep("Higher_Severity", 1),
               rep("Non_SjD", 2),
               rep("Lower_Severity", 7), #GSE127952
               rep("Higher_Severity", 1),
               rep("Non_SjD", 6))
saveRDS(condition, file = "data_intermediate/06_condition_vector.rds")

#for full scale analysis, the conditions remain the same other than merging the SjD subgroups
broader_condition <- c(rep("Non_SjD", 6), #Our ClariomD Data
                       rep("SjD", 6), 
                       rep("SjD", 2), #GSE23117
                       rep("Non_SjD", 5),
                       rep("SjD", 8),
                       rep("SjD", 5), #GSE40568
                       rep("Non_SjD", 3),
                       rep("SjD", 2), #GSE80805
                       rep("Non_SjD", 2),
                       rep("SjD", 8), #GSE127952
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
# volcano plots ----------------------------------------------- ------------

#broader results
results_SjDvsNon <- results_SjDvsNon %>% 
  mutate(Expression = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
results_SjDvsNon$Expression <- factor(results_SjDvsNon$Expression, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_SjDvsNon <- ggplot(data = results_SjDvsNon, aes(x = logFC, y = -log10(adj.P.Val), color = Expression)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() + labs(title = "SjD vs Non SjD") + theme(plot.title = element_text(hjust = 0.5, size=18))

ggsave("output/06_merged_output/volcano_SjDvsNon.png", plot = volcano_SjDvsNon, dpi = 600, width = 8, height = 6)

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
  theme_minimal() + labs(title = "Lower-Severity vs Non SjD") + theme(plot.title = element_text(hjust = 0.5, size=18))

ggsave("output/06_merged_output/volcano_LowervsNon.png", plot = volcano_LowervsNon, dpi = 600, width = 8, height = 6)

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
  theme_minimal() + labs(title = "Higher-Severity vs Lower-Severity") + theme(plot.title = element_text(hjust = 0.5, size=18))

ggsave("output/06_merged_output/volcano_HighervsLower.png", plot = volcano_HighervsLower, dpi = 600, width = 8, height = 6)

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
  theme_minimal() + labs(title = "Higher-Severity vs Non SjD") + theme(plot.title = element_text(hjust = 0.5, size=18))

ggsave("output/06_merged_output/volcano_HighervsNon.png", plot = volcano_HighervsNon, dpi = 600, width = 8, height = 6)

sum(results_HighervsNon$Expression == "Up", na.rm = TRUE)
sum(results_HighervsNon$Expression == "Down", na.rm = TRUE)

# Run GSEA ----------------------------------------------------------------

#make lists of all results t statistic and symbol
ranked_genes_LowervsNon <- setNames(results_LowervsNon$t, rownames(results_LowervsNon))
ranked_genes_HighervsLower <- setNames(results_HighervsLower$t, rownames(results_HighervsLower))
ranked_genes_HighervsNon <- setNames(results_HighervsNon$t, rownames(results_HighervsNon))
ranked_genes_broad <- setNames(results_SjDvsNon$t, rownames(results_SjDvsNon))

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

write.csv(gsea_res_LowervsNon@result, "output/06_merged_output/GSEAresult_LowervsNon.csv", row.names = FALSE)
write.csv(gsea_res_HighervsLower@result, "output/06_merged_output/GSEAresult_HighervsLower.csv", row.names = FALSE)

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
merged_LowervsNon_gsea_dotplot <- enrichplot::dotplot(gsea_res_LowervsNon, showCategory = nrow(gsea_res_LowervsNon@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_LowervsNon_gsea_dotplot.png", plot = merged_LowervsNon_gsea_dotplot, dpi = 600, width = 8, height = 6)

merged_HighervsLower_gsea_dotplot <- enrichplot::dotplot(gsea_res_HighervsLower, showCategory =  nrow(gsea_res_HighervsLower@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_HighervsLower_gsea_dotplot.png", plot = merged_HighervsLower_gsea_dotplot, dpi = 600,  width = 8, height = 6)

merged_HighervsNon_gsea_dotplot <- enrichplot::dotplot(gsea_res_HighervsNon, showCategory =  nrow(gsea_res_HighervsNon@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_HighervsNon_gsea_dotplot.png", plot = merged_HighervsNon_gsea_dotplot, dpi = 600, width = 8, height = 6)

merged_broad_gsea_dotplot <- enrichplot::dotplot(gsea_res_broad, showCategory =  nrow(gsea_res_broad@result)) + 
  labs(x = "Gene Ratio", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_broad_gsea_dotplot.png", plot = merged_broad_gsea_dotplot, dpi = 600, width = 8, height = 6)

#Make GSEA results into ridgeplots

#visualize the hallmark enriched pathways by LogFC using ridgeplot function
merged_LowervsNon_gsea_ridgeplot <- ridgeplot(gsea_res_LowervsNon) + 
  labs(x = "t-statistic", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_LowervsNon_gsea_ridgeplot.png", plot = merged_LowervsNon_gsea_ridgeplot, dpi = 600, width = 8, height = 6)

merged_HighervsLower_gsea_ridgeplot <- ridgeplot(gsea_res_HighervsLower) + 
  labs(x = "t-statistic", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_HighervsLower_gsea_ridgeplot.png", plot = merged_HighervsLower_gsea_ridgeplot, dpi = 600, width = 8, height = 6)

merged_HighervsNon_gsea_ridgeplot <- ridgeplot(gsea_res_HighervsNon) + 
  labs(x = "t-statistic", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_HighervsNon_gsea_ridgeplot.png", plot = merged_HighervsNon_gsea_ridgeplot, dpi = 600, width = 8, height = 6)

merged_broad_gsea_ridgeplot <- ridgeplot(gsea_res_broad) + 
  labs(x = "t-statistic", y = "Hallmark Gene Sets") + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 8))
ggsave("output/06_merged_output/merged_broad_gsea_ridgeplot.png", plot = merged_broad_gsea_ridgeplot, dpi = 600, width = 8, height = 6)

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

percent_var <- pca_before$sdev^2 / sum(pca_before$sdev^2) * 100

pcaplot1 <- ggplot(pca_data_before, aes(x = PC1, y = PC2, color = Platform, shape = Condition)) + 
  geom_point(size = 3) +
  theme_minimal() + 
  labs(
    x = paste0("PC1: ", round(percent_var[1], 1), "% variance"), 
    y = paste0("PC2: ", round(percent_var[2], 1), "% variance")
  )

ggsave("output/06_merged_output/merged_pca_beforecorrect.png", plot = pcaplot1, dpi = 600, width = 8, height = 6)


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
percent_var <- pca_after$sdev^2 / sum(pca_after$sdev^2) * 100

pcaplot2 <- ggplot(pca_data_after, aes(x = PC1, y = PC2, color = Platform, shape = Condition)) + geom_point(size = 3) +
  theme_minimal() + labs(x = paste0("PC1: ", round(percent_var[1], 1), "% variance"), y = paste0("PC2: ", round(percent_var[2], 1), "% variance"))
ggsave("output/06_merged_output/merged_pca_aftercorrect.png", plot = pcaplot2, dpi = 600, width = 8, height = 6)

saveRDS(expr_batchcorrected, "data_intermediate/06_expr_batchcorrected")

# PCA/clustering with focus score labels ----------------------------------

focus_scores <- c("0", "0", "0", "0", "0", "0", #Healthy ClariomD 
                  "1-1.5", "2.2", "1.97", "2", "1.2", "1.5", #SjD ClariomD
                  NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, #GSE23117
                  NA, NA, NA, NA, NA, NA, NA, NA, #GSE40568
                  NA, NA, NA, NA, #GSE80805
                  "<=2", "<=2", "<=2", "<=2", "<=2", "<=2", "<=2", "<=2", #GSE127952
                  "0", "0", "0", "0", "0", "0")  

tarpley_scores <- c(NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, #Our ClariomD data
                    "3-4", "3-4", "0","0","0","0","0", "1","1","1","1","1", "2", "2", "2", #GSE23117
                    NA, NA, NA, NA, NA, NA, NA, NA, #GSE40568
                    NA, NA, NA, NA,#GSE80805
                    NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA) #GSE127952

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


# Calculate variance for each gene and pick the top 1000
gene_variance <- apply(expr_batchcorrected, 1, var)
top_genes_heatmap <- expr_batchcorrected[order(gene_variance, decreasing = TRUE)[1:1000], ]
anno_data <- data.frame(Condition = condition,
                        Focus_Score = focus_scores,
                        Tarpley_Score = tarpley_scores,
                        row.names = colnames(top_genes_heatmap))

#run pheatmap silently to gain the row-scaled, ward.D2 column tree
tmp_hm <- pheatmap(top_genes_heatmap,
                   scale = "row",
                   clustering_method = "ward.D2",
                   silent = TRUE)

#compute the optimal leaf order (Non_SjD left, Higher_Severity right)
other_levels <- setdiff(unique(as.character(anno_data$Condition)),
                        c("Non_SjD", "Higher_Severity"))
cond_order <- factor(anno_data$Condition,
                     levels = c("Non_SjD", other_levels, "Higher_Severity"))

dend_rot <- reorder(as.dendrogram(tmp_hm$tree_col),
                    wts = as.numeric(cond_order),
                    agglo.FUN = mean)

#Rotate the original hclust object directly (keeps $labels in original order)
hc_col_rot <- dendextend::rotate(tmp_hm$tree_col, order = labels(dend_rot))

#Plot using the untouched matrix and anno_data
png(filename = "output/06_merged_output/merged_clustered_heatmap.png",
    width = 10,
    height = 6,
    units = "in",
    res = 600)

mergedheatmap <- pheatmap(top_genes_heatmap,
                          scale = "row",
                          clustering_method = "ward.D2",
                          cluster_cols = hc_col_rot,
                          show_rownames = FALSE,
                          annotation_col = anno_data,
                          annotation_colors = anno_colors_full)

dev.off()

# DEG Heatmaps ------------------------------------------------------------

#Broad upregulated genes

#filter and sort degs
sorted_by_fc <- results_SjDvsNon[order(-results_SjDvsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

#subset which number to display
top_deg_symbols <- rownames(significant_results)[1:20]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

#order comparison
sortedtopheatmap <- top_genes_heatmap[, order(broader_condition == "SjD")]
anno_data = data.frame(Condition = broader_condition, row.names = colnames(top_genes_heatmap))

png(file = "output/06_merged_output/merged_degup_heatmap.png", 
    width = 10, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_broad)
dev.off()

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

png(file = "output/06_merged_output/merged_degdn_heatmap.png", 
    width = 10, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_broad)
dev.off()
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

png(file = "output/06_merged_output/dn_LowervsNon_heatmap.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap_LowervsNondn <- pheatmap(sortedtopheatmap, 
                       scale = "row", 
                       clustering_method = "ward.D2", 
                       cluster_cols = FALSE,
                       cluster_rows = TRUE,
                       show_rownames = TRUE,
                       show_colnames = FALSE,
                       annotation_col = anno_data,
                       annotation_colors = anno_colors_noHigher)

dev.off()

#LowervsNon upregulated genes 

sorted_by_fc <- results_LowervsNon[order(-results_LowervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noHigher <- top_genes_heatmap[, condition != "Higher_Severity"]
sortedtopheatmap <- top_genes_heatmap_noHigher[, order(condition_noHigher == "Lower_Severity")]
anno_data <- data.frame(Condition = condition_noHigher, row.names = colnames(top_genes_heatmap_noHigher))

png(file = "output/06_merged_output/up_LowervsNon_heatmap.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap_LowervsNonup <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_data,
                               annotation_colors = anno_colors_noHigher)
dev.off()
#HighervsLower downregulated genes

sorted_by_fc <- results_HighervsLower[order(results_HighervsLower$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noNon <- top_genes_heatmap[, condition != "Non_SjD"]
sortedtopheatmap <- top_genes_heatmap_noNon[, order(condition_noNon == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noNon, row.names = colnames(top_genes_heatmap_noNon))

png(file = "output/06_merged_output/dn_HighervsLower_heatmap.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap_HighervsLowerdn <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                              show_colnames = FALSE,
                               annotation_col = anno_data,
                              annotation_colors = anno_colors_noNon)
dev.off()
#HighervsLower upregulated genes

sorted_by_fc <- results_HighervsLower[order(-results_HighervsLower$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noNon <- top_genes_heatmap[, condition != "Non_SjD"]
sortedtopheatmap <- top_genes_heatmap_noNon[, order(condition_noNon == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noNon, row.names = colnames(top_genes_heatmap_noNon))

png(file = "output/06_merged_output/up_HighervsLower_heatmap.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap_HighervsLowerup <- pheatmap(sortedtopheatmap, 
                              scale = "row", 
                              clustering_method = "ward.D2", 
                              cluster_cols = FALSE,
                              cluster_rows = TRUE,
                              show_rownames = TRUE,
                              show_colnames = FALSE,
                              annotation_col = anno_data,
                              annotation_colors = anno_colors_noNon)

dev.off()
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

png(file = "output/06_merged_output/dn_HighervsNon_heatmap.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap_HighervsNondn <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_col,
                               annotation_colors = anno_colors_noLower)

dev.off()

#HighervsNon upregulated genes 

sorted_by_fc <- results_HighervsNon[order(-results_HighervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)

top_deg_symbols <- rownames(significant_results)[1:10]
top_genes_heatmap <- expr_batchcorrected[top_deg_symbols, ]

top_genes_heatmap_noHigher <- top_genes_heatmap[, condition != "Lower_Severity"]
sortedtopheatmap <- top_genes_heatmap_noHigher[, order(condition_noLower == "Higher_Severity")]
anno_data <- data.frame(Condition = condition_noLower, row.names = colnames(top_genes_heatmap_noHigher))

png(file = "output/06_merged_output/up_HighervsNon_heatmap.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

degheatmap_HighervsNonup <- pheatmap(sortedtopheatmap, 
                               scale = "row", 
                               clustering_method = "ward.D2", 
                               cluster_cols = FALSE,
                               cluster_rows = TRUE,
                               show_rownames = TRUE,
                               show_colnames = FALSE,
                               annotation_col = anno_data,
                               annotation_colors = anno_colors_noLower)
dev.off()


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


write.csv(ora_go@result, "output/06_merged_output/merged_ora_HighervsLowerup_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_HighervsLowerup_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

#make cnet plot
edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged_cnetplot_HighervsLowerup.png", plot = connectplot, dpi = 600, width = 12, height = 6)

#HighervsLower downregulated

sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

write.csv(ora_go@result, "output/06_merged_output/merged_ora_HighervsLowerdn_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_HighervsLowerdn_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged_cnetplot_HighervsLowerdn.png", plot = connectplot, dpi = 600, width = 12, height = 6)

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

write.csv(ora_go@result, "output/06_merged_output/merged_ora_LowervsNonup_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_LowervsNonup_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged_cnetplot_LowervsNonup.png", plot = connectplot, dpi = 600, width = 12, height = 6)

#LowervsNon downregulated

#Performs ORA
sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

write.csv(ora_go@result, "output/06_merged_output/merged_ora_LowervsNondn_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_LowervsNondn_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

# CNET commented out as ORA LowervsNon dn is empty, throws error
# edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
# connectplot <- cnetplot(edox, foldChange=geneList)
# ggsave("output/06_merged_output/merged_cnetplot_LowervsNondn.png", plot = connectplot, dpi = 600, width = 12, height = 6)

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

write.csv(ora_go@result, "output/06_merged_output/merged_ora_broadup_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_broadup_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged_cnetplot_broadup.png", plot = connectplot, dpi = 600, width = 12, height = 6)

#broad downregulated 
sig_dn = subset(significant_results2, logFC < 0)
sig_entrez_dn <- bitr(unique(rownames(sig_dn)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_dn, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

write.csv(ora_go@result, "output/06_merged_output/merged_ora_broaddn_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_broaddn_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

#Commented out as it throws error due to empty ora object
# edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
# connectplot <- cnetplot(edox, foldChange=geneList)
# ggsave("output/06_merged_output/merged_cnetplot_broaddn.png", plot = connectplot, dpi = 600, width = 12, height = 6)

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

write.csv(ora_go@result, "output/06_merged_output/merged_ora_HighervsNondn_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_HighervsNondn_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged_cnetplot_HighervsNondn.png", plot = connectplot, dpi = 600, width = 12, height = 6)



sig_up = subset(significant_results2, logFC > 0)
sig_entrez_up <- bitr(unique(rownames(sig_up)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora_go <- enrichGO(gene = sig_entrez_up, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

write.csv(ora_go@result, "output/06_merged_output/merged_ora_HighervsNonup_result.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(ora_go, showCategory = 15) + theme(axis.text.y = element_text(size = 10))
ggsave("output/06_merged_output/merged_ora_HighervsNonup_dotplot.png", plot = oraplot, dpi = 600, width = 6, height = 6)

edox <- setReadable(ora_go, 'org.Hs.eg.db', 'ENTREZID')
connectplot <- cnetplot(edox, foldChange=geneList)
ggsave("output/06_merged_output/merged_cnetplot_HighervsNonup.png", plot = connectplot, dpi = 600, width = 12, height = 6)


# Violin plots ------------------------------------------------------------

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

top_deg_ordered <- top_deg %>% mutate(condition = factor(condition, levels = violin_order))

violin_CXCL9 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_CXCL9 <- violin_CXCL9 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_CXCL9, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "CXCL9") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_Cxcl9.png", plot = violin_CXCL9, dpi = 600, width = 6, height = 6)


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

violin_IFI44L <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_IFI44L <- violin_IFI44L +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_IFI44L, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "IFI44L") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/06_merged_output/violin_Ifi44l.png", plot = violin_IFI44L, dpi = 600, width = 6, height = 6)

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


violin_IFI44 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_IFI44 <- violin_IFI44 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_IFI44, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "IFI44") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")

ggsave("output/06_merged_output/violin_Ifi44.png", plot = violin_IFI44, dpi = 600, width = 6, height = 6)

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


violin_CCL18 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_CCL18 <- violin_CCL18 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_CCL18, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "CCL18") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_ccl18.png", plot = violin_CCL18, dpi = 600, width = 6, height = 6)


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

violin_IGSF6 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_IGSF6 <- violin_IGSF6 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_IGSF6, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "IGSF6") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_IGSF6.png", plot = violin_IGSF6, dpi = 600, width = 6, height = 6)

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

violin_ADAMDEC1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_ADAMDEC1 <- violin_ADAMDEC1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_ADAMDEC1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "ADAMDEC1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")

ggsave("output/06_merged_output/violin_ADAMDEC1.png", plot = violin_ADAMDEC1, dpi = 600, width = 6, height = 6)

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

violin_KLK1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_KLK1 <- violin_KLK1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_KLK1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "KLK1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                      plot.title.position = "plot")
ggsave("output/06_merged_output/violin_KLK1.png", plot = violin_KLK1, dpi = 600, width = 6, height = 6)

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

violin_CALML5 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_CALML5 <- violin_CALML5 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_CALML5, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "CALML5") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/06_merged_output/violin_CALML5.png", plot = violin_CALML5, dpi = 600, width = 6, height = 6)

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

violin_METRN <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_METRN <- violin_METRN +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_METRN, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "METRN") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_METRN.png", plot = violin_METRN, dpi = 600, width = 6, height = 6)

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

violin_ITLN1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_ITLN1 <- violin_ITLN1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_ITLN1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "ITLN1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")

ggsave("output/06_merged_output/violin_ITLN1.png", plot = violin_ITLN1, dpi = 600, width = 6, height = 6)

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

violin_TAC1 <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_TAC1 <- violin_TAC1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_TAC1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "TAC1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")

ggsave("output/06_merged_output/violin_TAC1.png", plot = violin_TAC1, dpi = 600, width = 6, height = 6)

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

violin_MSMB <- ggplot(top_deg_ordered, aes(x = condition, y = expression)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_MSMB <- violin_MSMB +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_MSMB, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "MSMB") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/06_merged_output/violin_MSMB.png", plot = violin_MSMB, dpi = 600, width = 6, height = 6)

