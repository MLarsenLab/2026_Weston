# -------------------------------------------------------------------------
#Title: Comparison of ORA results across disease stages and species
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: 
#Output files: 
#Resources consulted:
#Gemini 3.1, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html were employed in 
#helping draft, test, and debug this program. 

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

#This script runs compare cluster on the combined human dataset

#https://yulab-smu.top/biomedical-knowledge-mining-book/029-compareCluster.html
#Gemini 3.1


# Compare significant results between human SjD stages --------------------
source("scripts/00_libraries.R")


#generate sets of significant results for each comparison
sig_results_onset <- subset(results_onset, adj.P.Val < 0.05)
sig_results_onset <- subset(sig_results_onset, logFC > 0)
sig_results_progression <- subset(results_progression, adj.P.Val < 0.05)
sig_results_progression <- subset(sig_results_progression, logFC > 0)
sig_results_drastic <- subset(results_drastic, adj.P.Val < 0.05)
sig_results_drastic <- subset(sig_results_drastic, logFC > 0)
#retrieve entrez id for each significant result list for GO
entrez_onset <- bitr(unique(rownames(sig_results_onset)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_progression <- bitr(unique(rownames(sig_results_progression)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_drastic <- bitr(unique(rownames(sig_results_drastic)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

#build comparison for compareCluster
list_for_comparison <- list("Early Onset" = entrez_onset, "Later Progression" = entrez_progression)
# list_for_comparison_2 <- list("Early Onset" = entrez_onset, "Late vs None" = entrez_drastic, "Later Progression" = entrez_progression)

#run compareCluster
comparedgo <- compareCluster(geneCluster = list_for_comparison, 
                              fun = "enrichGO", 
                              OrgDb = org.Hs.eg.db, 
                              ont = "BP", 
                              pAdjustMethod = "BH")

compare_stages_cluster <- enrichplot::dotplot(comparedgo) + 
  labs(title = "GO Biological Process Enrichment across SjD Stage (p.adj < 0.05, logFC > 0") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/08_compare_cluster_output/compare_stages_ora.pdf", plot = compare_stages_cluster, width = 6, height = 6, useDingbats = FALSE)


#visualize DEG overlap
compare_venn <- ggVennDiagram(list_for_comparison, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Upregulated DEGs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/08_compare_cluster_output/compare_venn_stages_output_up.pdf", plot = compare_venn, width = 8, height = 6, useDingbats = FALSE)

sig_results_onset <- subset(results_onset, adj.P.Val < 0.05)
sig_results_onset <- subset(sig_results_onset, logFC < 0)
sig_results_progression <- subset(results_progression, adj.P.Val < 0.05)
sig_results_progression <- subset(sig_results_progression, logFC < 0)
#retrieve entrez id for each significant result list for GO
entrez_onset <- bitr(unique(rownames(sig_results_onset)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
entrez_progression <- bitr(unique(rownames(sig_results_progression)), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID

#build comparison for compareCluster
list_for_comparison <- list("Early Onset" = entrez_onset, "Later Progression" = entrez_progression)

compare_venn <- ggVennDiagram(list_for_comparison, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Downregulated DEGs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/08_compare_cluster_output/compare_venn_stages_output_dn.pdf", plot = compare_venn, width = 8, height = 6, useDingbats = FALSE)















venn_obj <- Venn(list_for_comparison_2)
region_data <- process_region_data(venn_obj)
print(region_data$name)
early_onset_only <- region_data$item[region_data$name == "Early Onset"][[1]]
early_symbols <- bitr(early_onset_only, fromType="ENTREZID", toType="SYMBOL", OrgDb=org.Hs.eg.db)
print(early_symbols)

# Cross species comparison ------------------------------------------------

#convert mouse results to human symbols
mouse_sig_res <- subset(mouse_sig_res, logFC > 0)
mouse_sig_symbols <- significant_results$SYMBOL
translated_genes <- orthologs(genes = mouse_sig_symbols, 
                              species = "mouse", 
                              human = FALSE)

mouse_as_human_entrez <- as.character(translated_genes$human_entrez)

#make cross species comparison
cross_species_list <- list("Early Onset" = entrez_onset, "Later Progression" = entrez_progression, "Mouse Model" = mouse_as_human_entrez)


#run compareCluster
compared_species_go <- compareCluster(geneCluster = cross_species_list, 
                                      fun = "enrichGO", 
                                      OrgDb = org.Hs.eg.db, 
                                      ont = "BP", 
                                      pAdjustMethod = "BH")

#visualize with dotplot
cross_species_cluster <- enrichplot::dotplot(compared_species_go) + 
  labs(title = "Conserved Biological Processes: Human SjD vs Mouse Model") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), axis.text.x = element_text(size = 11), axis.text.y = element_text(size=9))
ggsave("output/08_compare_cluster_output/cross_species_ora.pdf", plot = cross_species_cluster, width = 8, height = 6, useDingbats = FALSE)

cross_species_venn <- ggVennDiagram(cross_species_list, 
              label_alpha = 0,    
              set_color = "black") + 
              scale_fill_gradient(low = "#F4FAFE", high = "#4981BF", name = "Gene Count") +
              labs(title = "Shared Significant Genes Across Species") +
              scale_x_continuous(expand = expansion(mult = 0.3))+
              theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("output/08_compare_cluster_output/cross_species_venn.pdf", plot = cross_species_venn, width = 8, height = 6, useDingbats = FALSE)

unique_early <- setdiff(list_for_comparison[["Early Onset"]], list_for_comparison[["Later Progression"]])

core_genes <- Reduce(intersect, cross_species_list)
core_symbols <- bitr(core_genes, fromType="ENTREZID", toType="SYMBOL", OrgDb=org.Hs.eg.db)
print(core_symbols)








