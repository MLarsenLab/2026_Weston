# -------------------------------------------------------------------------
#Title: Comparison of ORA results across disease stages 
#Author: Oliver Kim
# Dependencies ------------------------------------------------------------
source("scripts/00_libraries.R")

#Results files from each limma comparison of the merged datasets
results_LowervsNon <- readRDS("data_intermediate/06_results_LowervsNon.rds")
results_HighervsLower <- readRDS("data_intermediate/06_results_HighervsLower.rds")
results_HighervsNon <- readRDS("data_intermediate/06_results_HighervsNon.rds")

#Venn diagram visualization --------------------

#generate sets of significant results for each comparison
sig_results_LowervsNon <- subset(results_LowervsNon, adj.P.Val < 0.05)
sig_results_LowervsNon_up <- subset(sig_results_LowervsNon, logFC > 0)
sig_results_LowervsNon_dn <- subset(sig_results_LowervsNon, logFC < 0)

sig_results_HighervsLower <- subset(results_HighervsLower, adj.P.Val < 0.05)
sig_results_HighervsLower_up <- subset(sig_results_HighervsLower, logFC > 0)
sig_results_HighervsLower_dn <- subset(sig_results_HighervsLower, logFC < 0)

sig_results_HighervsNon <- subset(results_HighervsNon, adj.P.Val < 0.05)
sig_results_HighervsNon_up <- subset(sig_results_HighervsNon, logFC > 0)
sig_results_HighervsNon_dn <- subset(sig_results_HighervsNon, logFC < 0)

#retrieve symbol lists for each subset
symbol_LowervsNon_up <- unique(rownames(sig_results_LowervsNon_up))
symbol_LowervsNon_dn <- unique(rownames(sig_results_LowervsNon_dn))

symbol_HighervsLower_up <- unique(rownames(sig_results_HighervsLower_up))
symbol_HighervsLower_dn <- unique(rownames(sig_results_HighervsLower_dn))

symbol_HighervsNon_up <- unique(rownames(sig_results_HighervsNon_up))
symbol_HighervsNon_dn <- unique(rownames(sig_results_HighervsNon_dn))

#generate venn objects for the four major comparisons. Other comparisons may be of future interest
list_venn_all_up <- list("Lower vs Non" = symbol_LowervsNon_up, 
                         "Higher vs Lower" = symbol_HighervsLower_up, 
                         "Higher vs Non" = symbol_HighervsNon_up)
list_venn_all_dn <- list("Lower vs Non" = symbol_LowervsNon_dn, 
                         "Higher vs Lower" = symbol_HighervsLower_dn, 
                         "Higher vs Non" = symbol_HighervsNon_dn)
list_venn_both_up <- list("Lower vs Non" = symbol_LowervsNon_up, 
                       "Higher vs Lower" = symbol_HighervsLower_up)
list_venn_both_dn <- list("Lower vs Non" = symbol_LowervsNon_dn, 
                          "Higher vs Lower" = symbol_HighervsLower_dn)

#generate venn diagrams for each comparison

compare_venn_all_up <- ggVennDiagram(list_venn_all_up, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Upregulated DEGs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/09_compare_cluster_output/compare_venn_all_up.pdf", plot = compare_venn_all_up, width = 8, height = 6, useDingbats = FALSE)

compare_venn_all_dn <- ggVennDiagram(list_venn_all_dn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Downregulated DEGs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/09_compare_cluster_output/compare_venn_all_dn.pdf", plot = compare_venn_all_dn, width = 8, height = 6, useDingbats = FALSE)

compare_venn_both_up <- ggVennDiagram(list_venn_both_up, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Upregulated DEGs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/09_compare_cluster_output/compare_venn_both_up.pdf", plot = compare_venn_both_up, width = 8, height = 6, useDingbats = FALSE)

compare_venn_both_dn <- ggVennDiagram(list_venn_both_dn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Downregulated DEGs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/09_compare_cluster_output/compare_venn_both_dn.pdf", plot = compare_venn_both_dn, width = 8, height = 6, useDingbats = FALSE)

# venn_obj <- Venn(list_venn_both)
# region_data <- process_region_data(venn_obj)
# print(region_data$name)
# early_LowervsNon_only <- region_data$item[region_data$name == "Early LowervsNon"][[1]]
# print(early_LowervsNon_only)

# venn_obj <- Venn(list_venn)
# region_data <- process_region_data(venn_obj)
# print(region_data$name)
# early_LowervsNon_only <- region_data$item[region_data$name == "Early LowervsNon"][[1]]
# print(early_LowervsNon_only)

#ClusterCompare with GO ORA ----------------------------------------------

#same initial process as above, but first with conversion to entrezid

#retrieve entrez id for each significant result list for GO
entrez_LowervsNon_up <- bitr(unique(rownames(sig_results_LowervsNon_up)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_LowervsNon_dn <- bitr(unique(rownames(sig_results_LowervsNon_dn)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

saveRDS(entrez_LowervsNon_up, file = "data_intermediate/09_entrez_lownon_up.rds")
saveRDS(entrez_LowervsNon_dn, file = "data_intermediate/09_entrez_lownon_dn.rds")

entrez_HighervsLower_up <- bitr(unique(rownames(sig_results_HighervsLower_up)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_HighervsLower_dn <- bitr(unique(rownames(sig_results_HighervsLower_dn)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

entrez_HighervsNon_up <- bitr(unique(rownames(sig_results_HighervsNon_up)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_HighervsNon_dn <- bitr(unique(rownames(sig_results_HighervsNon_dn)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

#build comparisons for compareCluster
list_comparecluster_both_up <- list("Lower vs Non" = entrez_LowervsNon_up, 
                            "Higher vs Lower" = entrez_HighervsLower_up)
list_comparecluster_both_dn <- list("Lower vs Non" = entrez_LowervsNon_dn, 
                                   "Higher vs Lower" = entrez_HighervsLower_dn)
list_comparecluster_all_up <- list("Lower vs Non" = entrez_LowervsNon_up, 
                              "Higher vs Lower" = entrez_HighervsLower_up, 
                              "Higher vs Non" = entrez_HighervsNon_up)
list_comparecluster_all_dn <- list("Lower vs Non" = entrez_LowervsNon_dn, 
                                   "Higher vs Lower" = entrez_HighervsLower_dn, 
                                   "Higher vs Non" = entrez_HighervsNon_dn)

#run compareCluster for each
comparedgo_all_up <- compareCluster(geneCluster = list_comparecluster_all_up, 
                              fun = "enrichGO", 
                              OrgDb = org.Hs.eg.db, 
                              ont = "BP", 
                              pAdjustMethod = "BH")
comparedgo_all_dn <- compareCluster(geneCluster = list_comparecluster_all_dn, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH")
comparedgo_both_up <- compareCluster(geneCluster = list_comparecluster_both_up, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH")
comparedgo_both_dn <- compareCluster(geneCluster = list_comparecluster_both_dn, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH")

#generate dotplots for each go result

comparedgo_dot_all_up <- enrichplot::dotplot(comparedgo_all_up) + 
                          theme(axis.text.x = element_text(size = 8), 
                                axis.text.y = element_text(size = 10))
ggsave("output/09_compare_cluster_output/comparedgo_dot_all_up.pdf", 
       plot = comparedgo_dot_all_up, width = 6, height = 6, useDingbats = FALSE)

comparedgo_dot_all_dn <- enrichplot::dotplot(comparedgo_all_dn) + 
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 10))
ggsave("output/09_compare_cluster_output/comparedgo_dot_all_dn.pdf", 
       plot = comparedgo_dot_all_dn, width = 6, height = 6, useDingbats = FALSE)

comparedgo_dot_both_up <- enrichplot::dotplot(comparedgo_both_up) + 
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 10))
ggsave("output/09_compare_cluster_output/comparedgo_dot_both_up.pdf", 
       plot = comparedgo_dot_both_up, width = 6, height = 6, useDingbats = FALSE)

comparedgo_dot_both_dn <- enrichplot::dotplot(comparedgo_both_dn) + 
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 10))
ggsave("output/09_compare_cluster_output/comparedgo_dot_both_dn.pdf", 
       plot = comparedgo_dot_both_dn, width = 6, height = 6, useDingbats = FALSE)