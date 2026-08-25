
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
ggsave("output/13_miRNA_output/upmRNA_dnmiRNA_ora_cnetplot.pdf", plot = cnet, width = 8, height = 6, useDingbats = FALSE)

#list 2
go_enrich_mRNAdn_miRNAup <- enrichGO(gene = clean_summary_up$target_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)

oraplot <- enrichplot::dotplot(go_enrich_mRNAdn_miRNAup) + theme(axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/dnmRNA_upmiRNA_ora_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)


edox <- setReadable(go_enrich_mRNAdn_miRNAup, 'org.Hs.eg.db', 'ENTREZID')
cnet <- cnetplot(edox, foldChange=geneList)
ggsave("output/13_miRNA_output/dnmRNA_upmiRNA_ora_cnetplot.pdf", plot = cnet, width = 8, height = 6, useDingbats = FALSE)

#perform clusterCompare
#build comparison for compareCluster
list_for_comparison <- list("Low Severity vs Non SjD" = entrez_onset, "MiRNA Subset" = unique(clean_summary_dn$target_entrez))

#run compareCluster to contrast up DEGs and candidate miRNA-regulated DEG subset
comparedgo <- compareCluster(geneCluster = list_for_comparison, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH")
clusterplot <- enrichplot::dotplot(comparedgo) + theme(axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 10))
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
ggsave("output/13_miRNA_output/cnet_mir_upmRNA.pdf", plot = cnet_mir, width = 8, height = 6, useDingbats = FALSE)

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
ggsave("output/13_miRNA_output/cnet_mir_dnmRNA.pdf", plot = cnet_mir, width = 8, height = 6, useDingbats = FALSE)
