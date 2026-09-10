# -------------------------------------------------------------------------
#Title: miRNA anticorrelation pair analysis
#Author: Oliver Kim (Final Version) and Kennedi Weston (Draft)
# Dependencies ------------------------------------------------------------
#Included the project source instead of the library calls and installs
source("scripts/00_libraries.R")

#Results files from limma comparison and entrez IDs already pulled for cluster compare venn analysis
results_LowervsNon <- readRDS("data_intermediate/06_results_LowervsNon.rds")
entrez_LowervsNon_up <- readRDS("data_intermediate/09_entrez_lownon_up.rds")
entrez_LowervsNon_dn <- readRDS("data_intermediate/09_entrez_lownon_dn.rds")

# Integrate miRNAs with early comparison mRNA -----------------------------

#Used miRNAs that were differentially expressed from TAC software and Srdiar/CFG miRNA results file
#Location to miRNA results from Sridar/CFG "Z:\Next_Generation_Sequencing_Data\Microarray\2024 Human\miRNAdata_103024\MiRNA_10302024data.xlsx"
sig_miRNAs <- c("hsa-miR-379-5p", "hsa-miR-125a-5p", "hsa-miR-155-5p", "hsa-miR-1202", "hsa-miR-6716-5p", "hsa-miR-1587", "hsa-miR-6812-5p", 
                "hsa-miR-150-5p", "hsa-miR-6819-5p", "hsa-miR-6771-5p", "hsa-miR-7150", "hsa-miR-4690-5p"
)
#Split miRNAs into up and downregulated groups (per Excel spreadsheet)
up_miRNAs <- c("hsa-miR-155-5p", "hsa-miR-1202", "hsa-miR-6716-5p", "hsa-miR-1587", 
               "hsa-miR-6812-5p", "hsa-miR-150-5p", "hsa-miR-6819-5p", "hsa-miR-6771-5p", 
               "hsa-miR-7150", "hsa-miR-4690-5p")

down_miRNAs <- c("hsa-miR-379-5p", "hsa-miR-125a-5p")

#Split mRNAs into up and downregulated groups

#All upregulated mRNAs
up_mRNAs <- subset(results_LowervsNon, adj.P.Val < 0.05)
up_mRNAs <- subset(up_mRNAs, logFC > 0)
up_mRNAs <- rownames(up_mRNAs)

#Upregulated top 40 mRNAs
sorted_by_fc <- results_LowervsNon[order(-results_LowervsNon$logFC), ]
significant_results <- subset(sorted_by_fc, adj.P.Val < 0.05)
top_up <- rownames(significant_results)[1:40]

#All downregulated mRNAs
down_mRNAs <- subset(results_LowervsNon, adj.P.Val < 0.05)
down_mRNAs <- subset(down_mRNAs, logFC < 0)
down_mRNAs <- rownames(down_mRNAs)

#Downregulated top 40 mRNAs
sorted_by_fc <- results_LowervsNon[order(results_LowervsNon$logFC), ]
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

write.csv(raw_data, "output/13_miRNA_output/upmiRNA_dnmiRNA_multimir_raw.csv", row.names = FALSE)
write.csv(summary_df, "output/13_miRNA_output/upmiRNA_dnmiRNA_multimir_summary.csv", row.names = FALSE)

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

write.csv(raw_data, "output/13_miRNA_output/dnmiRNA_upmiRNA_multimir_raw.csv", row.names = FALSE)
write.csv(summary_df, "output/13_miRNA_output/dnmiRNA_upmiRNA_multimir_summary.csv", row.names = FALSE)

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
write.csv(go_enrich_mRNAup_miRNAdn@result, "output/13_miRNA_output/go_enrich_mRNAup_miRNAdn.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(go_enrich_mRNAup_miRNAdn) + theme(axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/upmRNA_dnmiRNA_ora_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)

edox <- setReadable(go_enrich_mRNAup_miRNAdn, 'org.Hs.eg.db', 'ENTREZID')
cnet <- cnetplot(edox, foldChange=geneList)
ggsave("output/13_miRNA_output/upmRNA_dnmiRNA_ora_cnetplot.pdf", plot = cnet, width = 8, height = 6, useDingbats = FALSE)

#list 2
go_enrich_mRNAdn_miRNAup <- enrichGO(gene = clean_summary_up$target_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05, qvalueCutoff  = 0.05, readable = TRUE)
write.csv(go_enrich_mRNAdn_miRNAup@result, "output/13_miRNA_output/go_enrich_mRNAdn_miRNAup.csv", row.names = FALSE)

oraplot <- enrichplot::dotplot(go_enrich_mRNAdn_miRNAup) + theme(axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/dnmRNA_upmiRNA_ora_dotplot.pdf", plot = oraplot, width = 6, height = 6, useDingbats = FALSE)


edox <- setReadable(go_enrich_mRNAdn_miRNAup, 'org.Hs.eg.db', 'ENTREZID')
cnet <- cnetplot(edox, foldChange=geneList)
ggsave("output/13_miRNA_output/dnmRNA_upmiRNA_ora_cnetplot.pdf", plot = cnet, width = 8, height = 6, useDingbats = FALSE)

#perform clusterCompare
#build comparison for compareCluster
list_for_comparison_up <- list("Lower vs Non" = entrez_LowervsNon_up, "MiRNA Subset" = unique(clean_summary_up$target_entrez))
list_for_comparison_dn <- list("Lower vs Non" = entrez_LowervsNon_dn, "MiRNA Subset" = unique(clean_summary_dn$target_entrez))

#run compareCluster to contrast up DEGs and candidate miRNA-regulated DEG subset
comparedgo_up <- compareCluster(geneCluster = list_for_comparison_up, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH")
clusterplot_up <- enrichplot::dotplot(comparedgo_up) + 
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/clusterplot_up.pdf", plot = clusterplot_up, width = 6, height = 6, useDingbats = FALSE)

comparedgo_dn <- compareCluster(geneCluster = list_for_comparison_dn, 
                                fun = "enrichGO", 
                                OrgDb = org.Hs.eg.db, 
                                ont = "BP", 
                                pAdjustMethod = "BH")
clusterplot_dn <- enrichplot::dotplot(comparedgo_dn) + 
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 10))
ggsave("output/13_miRNA_output/clusterplot_dn.pdf", plot = clusterplot_dn, width = 6, height = 6, useDingbats = FALSE)

# Create miRNA hub CNET plots ---------------------------------------------

clean_summary_dn <- subset(clean_summary_dn, clean_summary_dn$target_symbol != "NA")
unique_symbols <- unique(clean_summary_dn$target_symbol)
total_paired_vector <- setNames(results_LowervsNon$logFC, results_LowervsNon$SYMBOL)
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
total_paired_vector <- setNames(results_LowervsNon$logFC, results_LowervsNon$SYMBOL)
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
