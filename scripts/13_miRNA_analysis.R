
#Included the project source instead of the library calls and installs
source("scripts/00_libraries.R")

# Load in and process miRNA Clariom files ---------------------------------

# point to the folder containing your .CEL files
celFiles <- list.celfiles("data/raw/miRNAdata_103024_copy", full.names = TRUE)

# read SjD microRNA Data Human
SjDmiRNAData <- read.celfiles(celFiles)

# RMA background correction + normalization + summarization
expression_set <- oligo::rma(SjDmiRNAData)

# expression matrix (probes/transcripts x samples)
exprMatrix <- exprs(expression_set)
colnames(exprMatrix) <- c("Non_SjD 1","Non_SjD 2", "Non_SjD 3", "Non_SjD 4", "Non_SjD 5", "Non_SjD 6", "Non_SjD 7", "Non_SjD 8", "Non_SjD 9", "Non_SjD 10",
                          "SjD 1", "SjD 2", "SjD 3", "SjD 4", "SjD 5", "SjD 6", "SjD 7", "SjD 8", "SjD 9", "SjD 10")

#Define sample groups
sampleGroups <- ifelse(grepl("^Non_SjD", colnames(exprMatrix)), "Non-SjD", "SjD")
table(sampleGroups)
data.frame(sample = colnames(exprMatrix), group = sampleGroups)

#Load miRNA annotations from miRNA 4.0 array to concert _st to hsa-names
#Now points to a location within the raw data project folder
csvAnnot <- read.csv("data/raw/miRNA-4_0-st-v1.annotations.20160922.csv", 
                     comment.char = "#", stringsAsFactors = FALSE)

#Probe.Set.Name column is annotated in csv annot
key_matches <- sapply(csvAnnot, function(x) sum(rownames(exprMatrix) %in% as.character(x)))
print(key_matches)   

#Merge annotation onto expression data 
exprDF <- data.frame(transcript_id = rownames(exprMatrix), exprMatrix, check.names = FALSE)

merged <- merge(exprDF, csvAnnot, 
                by.x = "transcript_id", by.y = "Probe.Set.Name", 
                all.x = TRUE)
# sanity check - should be ~36353, not 0
sum(!is.na(merged$Transcript.ID.Array.Design.))  

#Filter for human miRNA probes 
human_ids <- !is.na(merged$Transcript.ID.Array.Design.) & 
  grepl("^hsa-", merged$Transcript.ID.Array.Design.)
human_probe_ids <- merged$transcript_id[human_ids]
humanExpr <- exprMatrix[rownames(exprMatrix) %in% human_probe_ids, ]
dim(humanExpr)

#Remove NA/zero-variance rows 
varVals <- apply(humanExpr, 1, var)
keepVar <- !is.na(varVals) & varVals > 0
humanExpr_filtered <- humanExpr[keepVar, ]
sum(is.na(humanExpr_filtered))   # confirm 0

#QC boxplot ---
cols <- c("Non-SjD" = "#4DBBD5", "SjD" = "#E64B35")
boxplot(humanExpr_filtered, outline = FALSE, las = 2, cex.axis = 0.8,
        col = cols[sampleGroups], border = "grey30",
        ylab = "Normalized log2 intensity", main = "Normalized miRNA Expression")
legend("topright", legend = names(cols), fill = cols, bty = "n")

#PCA
pca <- prcomp(t(humanExpr_filtered), scale. = TRUE)
pcaDF <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2],
                    Sample = colnames(humanExpr_filtered),
                    Group = as.factor(sampleGroups))

cols <- c("Non-SjD" = "#4DBBD5", "SjD" = "#E64B35")

p <- ggplot(pcaDF, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = Sample), size = 5, show.legend = FALSE) +
  scale_color_manual(values = cols) +
  labs(title = "PCA of miRNA Expression",
       x = paste0("PC1 (", round(summary(pca)$importance[2,1] * 100, 1), "% variance)"),
       y = paste0("PC2 (", round(summary(pca)$importance[2,2] * 100, 1), "% variance)")) +
  theme_minimal()

p   # view it in R before saving, to catch problems early

ggsave("pca_plot_3.png", plot = p, width = 8, height = 6, dpi = 300)

summary(pca)$importance[, 1:2]  # proportion of variance for PC1, PC2
percentVar <- (pca$sdev^2 / sum(pca$sdev^2))*100

#Hierarchical clustering
d <- dist(t(humanExpr_filtered))
plot(hclust(d), main = "Non-SjD vs SjD miRNA clustering")

#calculate variance for each gene and pick the top 1000
gene_variance <- apply(humanExpr, 1, var)
top_genes_heatmap <- humanExpr_filtered[order(gene_variance, decreasing = TRUE)[1:1000], ]

#create the heatmap with this filtered, manageable dataset
merged2heatmap <- pheatmap(top_genes_heatmap, 
                           scale = "row", 
                           clustering_method = "ward.D2", 
                           show_rownames = FALSE)


#Plot density distributons
#Curves should overlap
plotDensities(humanExpr,
              legend = FALSE,
              main = "Density of Normalized miRNA Expression")


# Set up design matrix and run limma ----------------------------------------------------
#here, I removed a redundant line that defined a design that was overwritten by a following piece of code
group <- factor(sampleGroups, levels = c("Non-SjD", "SjD"))
levels(group) <- make.names(levels(group))   # "Non-SjD" -> "Non.SjD"
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

# confirm columns are now NonSjD and SjD
design  

# confirm sample order intact
identical(colnames(humanExpr_filtered), colnames(exprMatrix)) 

# Build exprDF with correct column name
fit <- lmFit(humanExpr_filtered, design)
contrast <- makeContrasts(SjD_vs_NonSjD = SjD - Non.SjD, levels = design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

results <- topTable(fit2, coef = "SjD_vs_NonSjD", number = Inf, adjust.method = "BH")
head(results)
results$transcript_id <- rownames(results)

results_annotated <- merge(results, merged[, c("transcript_id", "Transcript.ID.Array.Design.")],
                           by = "transcript_id", all.x = TRUE)

results_annotated <- results_annotated[order(results_annotated$adj.P.Val), ]

head(results_annotated)

sig_results <- subset(results_annotated, adj.P.Val < 0.1 & abs(logFC) >= 1)
nrow(sig_results)
sig_results

write.csv(results_annotated, "limma_SjD_vs_NonSjD_all.csv", row.names = FALSE)
write.csv(sig_results, "limma_SjD_vs_NonSjD_significant.csv", row.names = FALSE)

#Note: the results of the above are not being used at the moment in the downstream code

#Instead, the following is employed. Subject to future change:
# top differentially expressed human miRNAs
#Used miRNAs that were differentially expressed from TAC software and Srdiar/CFG miRNA results file
#Location to miRNA results from Sridar/CFG "Z:\Next_Generation_Sequencing_Data\Microarray\2024 Human\miRNAdata_103024\MiRNA_10302024data.xlsx"
sig_miRNAs <- c("hsa-miR-379-5p", "hsa-miR-125a-5p", "hsa-miR-155-5p", "hsa-miR-1202", "hsa-miR-6716-5p", "hsa-miR-1587", "hsa-miR-6812-5p", 
                "hsa-miR-150-5p", "hsa-miR-6819-5p", "hsa-miR-6771-5p", "hsa-miR-7150", "hsa-miR-4690-5p"
)

# Integrate miRNAs with early comparison mRNA -----------------------------


#Here is where my analysis starts

#Split miRNAs into up and downregulated groups (per Excel spreadsheet)
up_miRNAs <- c("hsa-miR-155-5p", "hsa-miR-1202", "hsa-miR-6716-5p", "hsa-miR-1587", 
               "hsa-miR-6812-5p", "hsa-miR-150-5p", "hsa-miR-6819-5p", "hsa-miR-6771-5p", 
               "hsa-miR-7150", "hsa-miR-4690-5p")

down_miRNAs <- c("hsa-miR-379-5p", "hsa-miR-125a-5p")

#Split mRNAs into up and downregulated groups

#All upregulated mRNAs
up_mRNAs <- subset(results_onset, adj.P.Val < 0.05)
up_mRNAs <- subset(up_mRNAs, logFC > 0)
up_mRNAs <- rownames(up_mRNAs)

#Upregulated top 40 mRNAs
sorted_by_fc <- results_onset[order(-results_onset$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)
top_up <- rownames(significant_results)[1:40]

#All downregulated mRNAs
down_mRNAs <- subset(results_onset, adj.P.Val < 0.05)
down_mRNAs <- subset(down_mRNAs, logFC < 0)
down_mRNAs <- rownames(down_mRNAs)

#Downregulated top 40 mRNAs
sorted_by_fc <- results_onset[order(results_onset$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)
top_dn <- rownames(significant_results)[1:40]



# Run miRNA-mRNA pair comparisons  ----------------------------------------


#Cross over database check, upregulated miRNAs against downregulated mRNAs
inter_up_mir <- get_multimir(
  org    = "hsa",                      
  mirna  = up_miRNAs,   
  target = down_mRNAs,  
  table   = "all",
  summary = TRUE,
  predicted.cutoff.type = "p",
  predicted.cutoff      = 20,
  use.tibble = TRUE)

raw_data <- inter_up_mir@data
summary_df <- inter_up_mir@summary

negative_pairs <- raw_data %>%
  filter(tolower(support_type) == "negative") %>%
  dplyr::select(mature_mirna_id, target_symbol) %>%
  distinct()

clean_summary_up <- summary_df %>%
  anti_join(negative_pairs, by = c("mature_mirna_id", "target_symbol"))

#Cross over database check, downregulated miRNAs against upregulated mRNAs
inter_down_mir <- get_multimir(
  org    = "hsa",                      
  mirna  = down_miRNAs,   
  target = up_mRNAs,  
  table   = "all",
  summary = TRUE,
  predicted.cutoff.type = "p",
  predicted.cutoff      = 20,
  use.tibble = TRUE)

raw_data <- inter_down_mir@data
summary_df <- inter_down_mir@summary

negative_pairs <- raw_data %>%
  filter(tolower(support_type) == "negative") %>%
  dplyr::select(mature_mirna_id, target_symbol) %>%
  distinct()

clean_summary_dn <- summary_df %>%
  anti_join(negative_pairs, by = c("mature_mirna_id", "target_symbol"))


# Perform GO search and clusterComparison ---------------------------------

#run GO search on the miRNA-mRNA pair target lists
#list 1
go_enrich_mRNAup_miRNAdn <- enrichGO(gene = clean_summary_dn$target_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)
oraplot <- enrichplot::dotplot(go_enrich_mRNAup_miRNAdn) + theme(axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/upmRNA_dnmiRNA_ora_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(go_enrich_mRNAup_miRNAdn, 'org.Hs.eg.db', 'ENTREZID')
cnet <- cnetplot(edox, foldChange=geneList)
ggsave("output/13_miRNA_output/upmRNA_dnmiRNA_ora_cnetplot.pdf", plot = cnet, width = 6, height = 6, useDingbats = FALSE)

#list 2
go_enrich_mRNAdn_miRNAup <- enrichGO(gene = clean_summary_up$target_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(go_enrich_mRNAdn_miRNAup) + theme(axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/dnmRNA_upmiRNA_ora_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)


edox <- setReadable(go_enrich_mRNAdn_miRNAup, 'org.Hs.eg.db', 'ENTREZID')
cnet <- cnetplot(edox, foldChange=geneList)
ggsave("output/13_miRNA_output/dnmRNA_upmiRNA_ora_cnetplot.pdf", plot = cnet, width = 6, height = 6, useDingbats = FALSE)

#perform clusterCompare
#build comparison for compareCluster
list_for_comparison <- list("High vs Low Severity DEGs" = entrez_progression, "Low Severity vs Non SjD DEGs" = entrez_onset, "MiRNA Subset" = unique(clean_summary_dn$target_entrez))

#run compareCluster to contrast up DEGs and candidate miRNA-regulated DEG subset
comparedgo <- compareCluster(geneCluster = list_for_comparison, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH")
clusterplot <- enrichplot::dotplot(comparedgo)
ggsave("output/13_miRNA_output/clusterplot.pdf", plot = clusterplot, width = 6, height = 6, useDingbats = FALSE)


# Create miRNA hub CNET plots ---------------------------------------------

clean_summary_dn <- subset(clean_summary_dn, clean_summary_dn$target_symbol != "NA")
unique_symbols <- unique(clean_summary_dn$target_symbol)
total_paired_vector <- setNames(results_onset$logFC, results_onset$SYMBOL)
small_paired_vector <- total_paired_vector[unique_symbols]
term2gene <- as.data.frame(clean_summary_dn[, c("mature_mirna_id", "target_symbol")])
term2gene <- na.omit(term2gene)
targets <- as.character(unique(term2gene$target_symbol))
mir_res <- enricher(gene = targets, 
                    TERM2GENE = term2gene, 
                    pvalueCutoff = 1,      # Keep all p-values
                    qvalueCutoff = 1,      # Keep all q-values
                    minGSSize = 1)
cnet_mir <- cnetplot(mir_res, foldChange = small_paired_vector)
ggsave("output/13_miRNA_output/cnet_mir_upmRNA.pdf", plot = cnet_mir, width = 6, height = 6, useDingbats = FALSE)

clean_summary_up <- subset(clean_summary_up, clean_summary_up$target_symbol != "NA")
unique_symbols <- unique(clean_summary_up$target_symbol)
total_paired_vector <- setNames(results_onset$logFC, results_onset$SYMBOL)
small_paired_vector <- total_paired_vector[unique_symbols]
term2gene <- as.data.frame(clean_summary_up[, c("mature_mirna_id", "target_symbol")])
term2gene <- na.omit(term2gene)
targets <- as.character(unique(term2gene$target_symbol))
mir_res <- enricher(gene = targets, 
                    TERM2GENE = term2gene, 
                    pvalueCutoff = 1,      # Keep all p-values
                    qvalueCutoff = 1,      # Keep all q-values
                    minGSSize = 1)
cnet_mir <- cnetplot(mir_res, foldChange = small_paired_vector)
ggsave("output/13_miRNA_output/cnet_mir_dnmRNA.pdf", plot = cnet_mir, width = 6, height = 6, useDingbats = FALSE)

# GO and KEGG from previous code ------------------------------------------
# 
# 
# # Query target genes (using validated databases for high confidence)
# targets <- get_multimir(org     = "hsa",
#                         mirna   = sig_miRNAs,
#                         table   = "validated", # validation records (mIRTarBase, TarBase)
#                         summary = TRUE)
# 
# # Extract unique target gene symbols or Entrez IDs
# target_genes <- unique(targets@data$target_symbol)
# 
# # Intersect to find targets that actively changed in your experiment
# final_gene_list <- intersect(target_genes, DGE_mrnas)
# 
# gene_ids <- bitr(final_gene_list, 
#                  fromType = "SYMBOL", 
#                  toType   = "ENTREZID", 
#                  OrgDb    = org.Hs.eg.db)
# 
# head(gene_ids$ENTREZID)
# # Perform KEGG Pathway Enrichment
# kegg_enrich <- enrichKEGG(gene         = gene_ids$ENTREZID,
#                           organism     = "hsa", 
#                           pvalueCutoff = 0.05,
#                           pAdjustMethod = "BH",
#                           qvalueCutoff = 1) # Set to 1 to prevent qvalue-based filtering crashes
# # Drop any rows where p.adjust or qvalue contains missing/NaN values
# kegg_enrich_clean <- kegg_enrich
# kegg_enrich_clean@result <- kegg_enrich_clean@result[!is.na(kegg_enrich_clean@result$p.adjust), ]
# 
# # Generate the KEGG Dot Plot
# library(enrichplot)
# dotplot(kegg_enrich_clean, 
#         showCategory = 20, 
#         title        = "KEGG Pathway Enrichment: miRNA-mRNA Targets")
# 
# # Print the number of valid Entrez IDs being passed
# print(length(unique(gene_ids$ENTREZID))) 
# # Convert the IDs inside the enrichment results
# kegg_enrich_readable <- setReadable(kegg_enrich, 
#                                     OrgDb = org.Hs.eg.db, 
#                                     keyType = "ENTREZID")
# # Convert to a standard data frame
# kegg_table <- as.data.frame(kegg_enrich_readable)
# # View the full table interactively in RStudio
# View(kegg_table)
# # View just the Pathway Description and the specific Genes involved
# print(kegg_table[, c("Description", "geneID")])
# # Export to a CSV file
# write.csv(kegg_table, file = "mRNAmiRNA_kegg_pathway_results.csv", row.names = FALSE)
# 
# #GO Terms BP, MF, CC Enrichment Pathway Analysis
# # Run GO (Gene Ontology) Biological Process Enrichment
# go_enrich <- enrichGO(
#   gene = gene_ids$ENTREZID,
#   OrgDb = org.Hs.eg.db,
#   ont = "BP",  # Biological Process
#   pvalueCutoff = 0.1,
#   readable = TRUE
# )
# dotplot(go_enrich, showCategory = 15, title = "GO Gene Ontology Biological Process Enrichment")
# go_bp <- enrichGO(gene = gene_ids$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP",
#                   pvalueCutoff = 0.1, readable = TRUE)
# write.csv(as.data.frame(go_bp), "GO_BP_enrichment.csv", row.names = FALSE)
# 
# # Run GO (Gene Ontology) Molecular Function Enrichment
# go_enrich <- enrichGO(
#   gene = gene_ids$ENTREZID,
#   OrgDb = org.Hs.eg.db,
#   ont = "MF",  # Molecular Function
#   pvalueCutoff = 0.1,
#   readable = TRUE
# )
# dotplot(go_enrich, showCategory = 15, title = "GO Gene Ontology Molceular Function Enrichment")
# 
# go_mf <- enrichGO(gene = gene_ids$ENTREZID, OrgDb = org.Hs.eg.db, ont = "MF",
#                   pvalueCutoff = 0.1, readable = TRUE)
# 
# write.csv(as.data.frame(go_mf), "GO_MF_enrichment.csv", row.names = FALSE)
# 
# # Run GO (Gene Ontology) Cellular Component Enrichment
# go_enrich <- enrichGO(
#   gene = gene_ids$ENTREZID,
#   OrgDb = org.Hs.eg.db,
#   ont = "CC",  # Cellular Component
#   pvalueCutoff = 0.1,
#   readable = TRUE
# )
# dotplot(go_enrich, showCategory = 15, title = "GO Gene Ontology Cellular Component Enrichment")
# 
# go_cc <- enrichGO(gene = gene_ids$ENTREZID, OrgDb = org.Hs.eg.db, ont = "CC",
#                   pvalueCutoff = 0.1, readable = TRUE)
# write.csv(as.data.frame(go_cc), "GO_CC_enrichment.csv", row.names = FALSE)





# old chunk ---------------------------------------------------------------

# 
# 
# # expression matrix (probes/transcripts x samples)
# exprMatrix <- exprs(expression_set)
# 
# # check what the IDs look like
# head(rownames(exprMatrix))
# allIDs <- rownames(exprMatrix)
# length(allIDs)
# #Identify which rows contains "hsa-"
# human_ids <- grepl("^hsa-", rownames(exprMatrix))
# 
# #Filtered matrix containing only the human data, discarding other multiple species sequences
# #_st would appear as the names 
# humanExpr <- exprMatrix[human_ids, ]
# 
# #Load miRNA annotations from miRNA 4.0 array to concert _st to hsa-names
# csvAnnot <- read.csv("data/raw/miRNA-4_0-st-v1.annotations.20160922.csv", 
#                      comment.char = "#", stringsAsFactors = FALSE)
# 
# # inspect column names - varies by release
# colnames(csvAnnot)
# # typical key column is "Transcript ID(Array Design)" or similar
# exprDF <- data.frame(transcript_id = rownames(exprMatrix), exprMatrix, 
#                      check.names = FALSE)
# # confirm it's "transcript_id"
# colnames(exprDF)[1]  
# merged <- merge(exprDF, csvAnnot, 
#                 by.x = "transcript_id", by.y = "Probe.Set.ID",
#                 all.x = TRUE)
# 
# csvAnnot$Probe.Set.Name <- as.character(csvAnnot$Probe.Set.Name)
# sum(exprDF$transcript_id %in% csvAnnot$Probe.Set.Name)  
# 
# # boxplot
# # increase bottom margin (mar = c(bottom, left, top, right))
# par(mar = c(10, 4, 4, 2) + 0.1)
# boxplot(exprMatrix,
#         las = 2,             # vertical labels
#         main = "Normalized intensities",
#         cex.axis = 0.7,      # shrink label font so long names fit
#         names = colnames(exprMatrix))  # make sure it's using your sample names
# 
# colnames(exprMatrix)
# 
# # # Library packages for PCA Plot
# # library(ggplot2)
# # library(ggrepel)
# 
# #Patient Sample Groups SjD vs Non-SjD
# sampleGroups <- c(
#   "ML_1A_SRNA01_10292024_(miRNA-4_0).CEL" = "SjD",       
#   "ML_2A_SRNA02_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_3A_SRNA03_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_4A_SRNA04_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_5A_SRNA05_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_6A_SRNA06_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_7A_SRNA07_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_8A_SRNA08_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_9A_SRNA09_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_10A_SRNA10_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_11A_SRNA11_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_12A_SRNA12_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_13A_SRNA13_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_14A_SRNA14_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_15A_SRNA15_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_16A_SRNA16_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_17A_SRNA17_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_18A_SRNA18_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_19A_SRNA19_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_20A_SRNA20_10292024_(miRNA-4_0).CEL" = "SjD"
# )
# sampleGroups <- sampleGroups[colnames(exprMatrix)]  
# groupLookup <- c(
#   "ML_1A_SRNA01_10292024_(miRNA-4_0).CEL" = "SjD",       
#   "ML_2A_SRNA02_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_3A_SRNA03_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_4A_SRNA04_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_5A_SRNA05_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_6A_SRNA06_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_7A_SRNA07_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_8A_SRNA08_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_9A_SRNA09_10292024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_10A_SRNA10_10292024_(miRNA-4_0).CEL" = "SjD",
#   "ML_11A_SRNA11_10302024_(miRNA-4_0).CEL" = "SjD",  #
#   "ML_12A_SRNA12_10302024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_13A_SRNA13_10302024_(miRNA-4_0).CEL" = "SjD",
#   "ML_14A_SRNA14_10302024_(miRNA-4_0).CEL" = "SjD",
#   "ML_15A_SRNA15_10302024_(miRNA-4_0).CEL" = "SjD",
#   "ML_16A_SRNA16_10302024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_17A_SRNA17_10302024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_18A_SRNA18_10302024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_19A_SRNA19_10302024_(miRNA-4_0).CEL" = "Non-SjD",
#   "ML_20A_SRNA20_10302024_(miRNA-4_0).CEL" = "SjD"
# )
# sampleGroups <- groupLookup[colnames(exprMatrix)]
# #PCA
# keepVar <- apply(exprMatrix, 1, var) > 0
# exprMatrix_filtered <- exprMatrix[keepVar, ]
# pca <- prcomp(t(exprMatrix_filtered), scale. = TRUE)
# dim(pca$x)  
# pcaDF <- data.frame(PC1 = pca$x[,1],
#                     PC2 = pca$x[,2],
#                     Sample = colnames(exprMatrix),
#                     Group = as.factor(sampleGroups))
# 
# p <- ggplot(pcaDF, aes(x = PC1, y = PC2, color = Group, label = Sample)) +
#   geom_point(size = 3) +
#   geom_text_repel(size = 3, max.overlaps = Inf) +
#   theme_minimal() +
#   labs(title = "SjD vs Non-SjD MicroRNAs")
# ggsave("pca_plot.png", plot = p, width = 8, height = 6, dpi = 300)
# summary(pca)$importance[, 1:2]  # proportion of variance for PC1, PC2
# 
# # human miRNA filtering (via merged Human miRNA 4.0 array annotation)
# human_miRNA <- merged[merged$Species.Scientific.Name == "Homo sapiens" &
#                         merged$Sequence.Type == "miRNA", ]
# common_ids <- intersect(human_miRNA$transcript_id, rownames(exprMatrix))
# humanExpr <- exprMatrix[common_ids, ]
# 
# # hierarchical clustering
# d <- dist(t(exprMatrix))
# plot(hclust(d), main = "Sample clustering")
# 
# group <- factor(sampleGroups, levels = c("Non-SjD", "SjD"),
#                 labels = c("NonSjD", "SjD"))  # relabel to valid names
# 
# design <- model.matrix(~0 + group)
# colnames(design) <- levels(group)
# 
# design  # confirm columns are now NonSjD and SjD
# # Build exprDF with correct column name
# exprDF <- data.frame(transcript_id = rownames(exprMatrix), exprMatrix, 
#                      check.names = FALSE, stringsAsFactors = FALSE)
# 
# head(exprDF$transcript_id)  # sanity check
# # Merge using the column that actually matched (Probe.Set.Name)
# merged <- merge(exprDF, csvAnnot,
#                 by.x = "transcript_id", by.y = "Probe.Set.Name",
#                 all.x = TRUE)
# 
# sum(!is.na(merged$Species.Scientific.Name))  # should be large, not 0
# 
# # Filter to human miRNA
# human_miRNA <- merged[merged$Species.Scientific.Name == "Homo sapiens" &
#                         merged$Sequence.Type == "miRNA", ]
# nrow(human_miRNA)  
# # Subset exprMatrix
# common_ids <- intersect(human_miRNA$transcript_id, rownames(exprMatrix))
# length(common_ids)  # should NOT be 0
# humanExpr <- exprMatrix[common_ids, ]
# dim(humanExpr)  # should now be e.g. ~2000+ x 20
# 
# fit <- lmFit(humanExpr, design)
# contrast <- makeContrasts(SjD - NonSjD, levels = design)
# fit2 <- contrasts.fit(fit, contrast)
# fit2 <- eBayes(fit2)
# results <- topTable(fit2, number = Inf, adjust.method = "BH", sort.by = "P")
# head(results, 20)
# 
# nameMap <- setNames(human_miRNA$Transcript.ID.Array.Design., human_miRNA$transcript_id)
# results$miRNA_name <- nameMap[rownames(results)]
# head(results[, c("miRNA_name", "logFC", "P.Value", "adj.P.Val")], 20)
# 
# mi_res_sig <- subset(results, P.Value < 0.1)
# mi_sig_up <- subset(mi_res_sig, logFC > 0)
# mi_sig_up_vec <- mi_sig_up$miRNA_name
# 
# mi_sig_dn <- subset(mi_res_sig, logFC < 0)
# mi_sig_dn_vec <- mi_sig_dn$miRNA_name
# write.csv(results, "output/12_miRNA_output/SjD_vs_NonSjD_miRNA_results.csv", row.names = TRUE)
# 

# Don't use for now -------------------------------------------------------

# 
# #MiRNA multiMiR R package prediction tool that uses databases such as TargetScan, miRDB, Diana-microT, and PITA 
# 
# # if (!requireNamespace("BiocManager", quietly = TRUE))
# #   install.packages("BiocManager")
# # BiocManager::renv::install("multiMiR")
# # library(multiMiR)
# 
# # top differentially expressed human miRNAs
# #Used miRNAs that were differentially expressed from TAC software and Srdiar/CFG miRNA results file
# #Location to miRNA results from Sridar/CFG "Z:\Next_Generation_Sequencing_Data\Microarray\2024 Human\miRNAdata_103024\MiRNA_10302024data.xlsx"
# # sig_miRNAs <- c("hsa-miR-379-5p", "hsa-miR-125a-5p", "hsa-miR-155-5p", "hsa-miR-1202", "hsa-miR-6716-5p", "hsa-miR-1587", "hsa-miR-6812-5p", 
# #                 "hsa-miR-150-5p", "hsa-miR-6819-5p", "hsa-miR-6771-5p", "hsa-miR-7150", "hsa-miR-4690-5p"
# # )
# 
# # Query predicted targets
# #Upregulated miRNAs and its predicted targets
# #Does not include Human Clariom D microarray data 
# #Do not run
# # predictions <- get_multimir(
# #   mirna = sig_miRNAs,
# #   org = "hsa",                # Human sequences
# #   table = "predicted",        # Exclusively search computational predictions
# #   summary = TRUE,             # Combines results into a single clean summary
# #   predicted.cutoff = 10,      # Keeps only the top 10% strongest predictions
# #   predicted.cutoff.type = "p"
# # )
# 
# # Extract the clean data frame of results
# predicted_targets_df <- predictions@summary
# head(predicted_targets_df)
# write.csv(predicted_targets_df, file = "output/12_miRNA_output/predicted_miRNA_genetargets.csv", row.names = FALSE)
# 
# # BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"))
# # BiocManager::install("enrichplot")
# # 
# # library(clusterProfiler)
# # library(org.Hs.eg.db)
# 
# # Extract unique target gene symbols
# #Ignore code 221-253, Used ShinyGO instead
# target_genes <- unique(multimir_results@summary$target_symbol)
# # 3. Convert Gene Symbols to Entrez IDs (required for pathway databases)
# gene_ids <- bitr(target_genes, 
#                  fromType = "SYMBOL", 
#                  toType = "ENTREZID", 
#                  OrgDb = org.Hs.eg.db)
# # Run KEGG Pathway Enrichment Analysis
# kegg_enrich <- enrichKEGG(
#   gene = gene_ids$ENTREZID,
#   organism = "hsa",
#   pvalueCutoff = 0.1
# )
# dotplot(kegg_enrich, showCategory = 15, title = "KEGG Pathway Enrichment Analysis")
# 
# # Convert the IDs inside the enrichment results
# kegg_enrich_readable <- setReadable(kegg_enrich, 
#                                     OrgDb = org.Hs.eg.db, 
#                                     keyType = "ENTREZID")
# # Convert to a standard data frame
# kegg_table <- as.data.frame(kegg_enrich_readable)
# 
# # View the full table interactively in RStudio
# View(kegg_table)
# 
# # View just the Pathway Description and the specific Genes involved
# print(kegg_table[, c("Description", "geneID")])
# 
# # Export to a CSV file
# write.csv(kegg_table, file = "output/12_miRNA_output/predictedtargets_kegg_pathway_results.csv", row.names = FALSE)
# 
# save.image("HumanSjDmiRNA_full_workspace.RData")
# load("miRNA_full_workspace.RData")
# ls()  # confirm everything came back

#08/07/2026 mRNA-miRNA interaction analysis with Human SjD vs NonSjD Clariom D microarray dataset only 
#Use this platform to integrate the other microarray datasets including Larsenlab Human SjD Clariom Dataset for mRNA-miRNA interaction
# Load Clariom D human .CEL files
# BiocManager::install(c("pd.clariom.d.human"))
# library(pd.clariom.d.human)
# library(oligo)
# BiocManager::install(c("affycoretools"))
# library(affycoretools)

# # point to the folder containing your .CEL files
# celFiles <- list.celfiles("Z:/Next_Generation_Sequencing_Data/Microarray/2024 Human/CEL_files_ClariomD", full.names = TRUE)
# # read SjD mRNA Data Human
# SjDmRNA <- read.celfiles(celFiles)
# pData(SjDmRNA)
# #remove sample 8A Clariom D human non-SjD sample
# SjDmRNA_filtered <- SjDmRNA[, !sampleNames(SjDmRNA) %in% "8A_(Clariom_D_Human).CEL"]
# pData(SjDmRNA_filtered)
# 
# #RMA normalization
# SjDmRNA_norm <- oligo::rma(SjDmRNA_filtered, target = "core")
# boxplot(SjDmRNA_filtered, target = "core", las = 2, col = "skyblue")
# SjDmRNA_norm
# all.eset <- annotateEset(SjDmRNA_norm, annotation(SjDmRNA_norm))
# all.eset
# 
# #Limma DGE
# library(limma)
# sampleNames(SjDmRNA_norm)
# sampleGroups <- c(
#   "10A_(Clariom_D_Human).CEL" = "SjD",
#   "12A_(Clariom_D_Human).CEL" = "Non-SjD",
#   "13A_(Clariom_D_Human).CEL" = "SjD",
#   "14A_(Clariom_D_Human).CEL" = "Non-SjD",
#   "18A_(Clariom_D_Human).CEL" = "SjD",
#   "19A_(Clariom_D_Human).CEL" = "Non-SjD",
#   "1A_(Clariom_D_Human).CEL"  = "SjD",
#   "4A_(Clariom_D_Human).CEL"  = "SjD",
#   "5A_(Clariom_D_Human).CEL"  = "SjD",
#   "6A_(Clariom_D_Human).CEL"  = "Non-SjD",
#   "7A_(Clariom_D_Human).CEL"  = "Non-SjD"
# )
# # Convert your mapped groups into a clean factor vector matching the array order
# group_mRNA <- factor(sampleGroups[sampleNames(SjDmRNA_norm)])

# # Build the design matrix for limma
# design <- model.matrix(~0 + group_mRNA)
# colnames(design) <- levels(group_mRNA)
# colnames(design) <- make.names(colnames(design))
# # View it to confirm everything aligns perfectly
# print(design)
# 
# # Define the contrast comparison
# cm <- makeContrasts(
#   SjD_vs_NonSjD = SjD - Non.SjD,
#   levels = design
# )
# 
# # Fit the linear model to your normalized data 
# fit <- lmFit(SjDmRNA_norm, design = design)
# # Apply your contrast matrix to the fit
# fit2 <- contrasts.fit(fit, contrasts = cm)
# # Compute Empirical Bayes statistics
# fit2 <- eBayes(fit2)
# # Extract all genes for your specific comparison
# deg_table <- topTable(fit2, coef = "SjD_vs_NonSjD", number = Inf)
# # View the top 6 most significantly changed genes
# head(deg_table)

# # Install the specific chip annotation database
# BiocManager::install("clariomdhumantranscriptcluster.db")
# library(clariomdhumantranscriptcluster.db)

# # Create new columns directly inside your limma topTable output
# # mapIds reads your row names (Transcript IDs) and grabs the corresponding Gene Symbol
# deg_table$SYMBOL <- mapIds(
#   clariomdhumantranscriptcluster.db,
#   keys = rownames(deg_table),
#   column = "SYMBOL",
#   keytype = "PROBEID",
#   multiVals = "first" # Drops duplicate transcripts and picks the primary gene symbol mapping
# )
# 
# # Repeat to pull down the Entrez ID 
# deg_table$ENTREZID <- mapIds(
#   clariomdhumantranscriptcluster.db,
#   keys = rownames(deg_table),
#   column = "ENTREZID",
#   keytype = "PROBEID",
#   multiVals = "first"
# )
# 
# # Filter out any background transcript rows that didn't map to a real gene symbol
# deg_table_genes <- na.omit(deg_table)
# 
# # Check your newly converted table
# head(deg_table_genes)
# colnames(deg_table)
# 
# #Integrate mRNA with miRNA for interaction analysis
# # Filter for significant genes (e.g., nominal p-value < 0.05 and absolute logFC > 1)
# # Adjust these thresholds based on your specific experiment size
# deg_table_genes <- subset(deg_table, P.Value < 0.1 & abs(logFC) > 1)
# 
# # Extract the Official Gene Symbols (assumes column name 'SYMBOL' from your annotation step)
# # Using na.omit ensures we don't pass empty 'NA' strings to multiMiR
# significant_mRNA_symbols <- na.omit(deg_table_genes$SYMBOL)
# 
# # Keep only unique gene names (multiMiR runs faster if duplicate genes are removed)
# significant_mRNA_symbols <- unique(significant_mRNA_symbols)
# 
# # Check how many final target genes you are querying
# print(length(significant_mRNA_symbols))
# 
# write.csv(deg_table_genes, "DEG_mRNA_results.csv", row.names = TRUE)
# write.csv(significant_mRNA_symbols, "significant_mRNA_results.csv", row.names = TRUE)


