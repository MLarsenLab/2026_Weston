# -------------------------------------------------------------------------
#Title: Comparison of ORA results across disease stages 
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 8/24/26
#R version: 4.5.1
#Description: 
#Output files: 
#Resources consulted:
#Gemini 3.1, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html were employed in 
#helping draft, test, and debug this program. 

# Compare significant results between human SjD stages --------------------
source("scripts/00_libraries.R")

#generate sets of significant results for each comparison
sig_results_onset <- subset(results_onset, adj.P.Val < 0.05)
sig_results_onset <- subset(sig_results_onset, logFC > 0)

sig_results_progression <- subset(results_progression, adj.P.Val < 0.05)
sig_results_progression <- subset(sig_results_progression, logFC > 0)

sig_results_drastic <- subset(results_drastic, adj.P.Val < 0.05)
sig_results_drastic <- subset(sig_results_drastic, logFC < 0)

symbol_onset <- unique(rownames(sig_results_onset))
symbol_progression <- unique(rownames(sig_results_progression))
symbol_drastic <- unique(rownames(sig_results_drastic))

list_venn <- list("Early Onset" = symbol_onset, "Late vs None" = symbol_drastic, "Later Progression" = symbol_progression)
list_venn_2 <- list("Lower vs Non SjD" = symbol_onset, "Higher vs Lower" = symbol_progression)

venn_obj <- Venn(list_venn)
region_data <- process_region_data(venn_obj)
print(region_data$name)
early_onset_only <- region_data$item[region_data$name == "Early Onset"][[1]]
print(early_onset_only)

#visualize DEG overlap
compare_venn <- ggVennDiagram(list_venn_2, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Upregulated DEGs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/09_compare_cluster_output/compare_venn_stages_output_up.pdf", plot = compare_venn, width = 8, height = 6, useDingbats = FALSE)


#retrieve entrez id for each significant result list for GO
entrez_onset <- bitr(unique(rownames(sig_results_onset)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_progression <- bitr(unique(rownames(sig_results_progression)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_drastic <- bitr(unique(rownames(sig_results_drastic)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

#build comparison for compareCluster
list_for_comparison <- list("Lower Severity vs Non SjD" = entrez_onset, "Higher vs Lower Severity" = entrez_progression)
list_for_comparison_2 <- list("Early Onset" = entrez_onset, "Late vs None" = entrez_drastic, "Later Progression" = entrez_progression)

#run compareCluster
comparedgo <- compareCluster(geneCluster = list_for_comparison, 
                              fun = "enrichGO", 
                              OrgDb = org.Hs.eg.db, 
                              ont = "BP", 
                              pAdjustMethod = "BH")

compare_stages_cluster <- enrichplot::dotplot(comparedgo) + theme(axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 10))
ggsave("output/09_compare_cluster_output/compare_stages_ora_up.pdf", plot = compare_stages_cluster, width = 6, height = 6, useDingbats = FALSE)

sig_results_onset <- subset(results_onset, adj.P.Val < 0.05)
sig_results_onset <- subset(sig_results_onset, logFC < 0)
sig_results_progression <- subset(results_progression, adj.P.Val < 0.05)
sig_results_progression <- subset(sig_results_progression, logFC < 0)

list_venn_2 <- list("Lower vs Non SjD" = symbol_onset, "Higher vs Lower" = symbol_progression)

#retrieve entrez id for each significant result list for GO
entrez_onset <- bitr(unique(rownames(sig_results_onset)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_progression <- bitr(unique(rownames(sig_results_progression)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

#build comparison for compareCluster

compare_venn <- ggVennDiagram(list_venn_2, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Downregulated DEGs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/09_compare_cluster_output/compare_venn_stages_output_dn.pdf", plot = compare_venn, width = 8, height = 6, useDingbats = FALSE)

venn_obj <- Venn(list_venn)
region_data <- process_region_data(venn_obj)
print(region_data$name)
early_onset_only <- region_data$item[region_data$name == "Early Onset"][[1]]
print(early_onset_only)
