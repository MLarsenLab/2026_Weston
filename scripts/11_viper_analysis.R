# -------------------------------------------------------------------------
#Title: Analysis of microarray data using VIPER a
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 8/24/26
#R version: 4.5.1
#Description: 

#Input files: 
#Output files: 
#Resources consulted:

# script ------------------------------------------------------------------


source("scripts/00_libraries.R")

# net <- readr::read_csv("https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv") %>%
#   dplyr::rename(mor = weight) %>%
#   dplyr::select(source, target, mor)
# 
# # Save locally for future offline use
# saveRDS(net, "collectri_human.rds")

# #build the network using doRothEa
# data(dorothea_hs, package = "dorothea")

# #filter by confidence levels
# network <- dorothea_hs %>% filter(confidence %in% c("A", "B", "C"))

#run VIPER using decoupleR
viper_result <- decoupleR::run_viper(mat = expr_batchcorrected,
  network = net,
  .source = "source",
  .target = "target",
  .mor = "mor",
  minsize = 5,
  pleiotropy = TRUE,
  verbose = FALSE)

#make an activity matrix from
activity_matrix <- viper_result %>%
  filter(statistic == "viper") %>%
  dplyr::select(source, condition, score) %>%
  tidyr::pivot_wider(
    names_from = condition,
    values_from = score
  ) %>%
  tibble::column_to_rownames("source") %>%
  as.matrix()

#run limma to contrast groups, just like previous
group <- factor(condition)
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
fit <- lmFit(activity_matrix, design)
contrasting <- makeContrasts(Lower_Severity_vs_Non_SjD = Lower_Severity - Non_SjD,  
                                 Higher_Severity_vs_Lower_Severity = Higher_Severity - Lower_Severity,       
                                 Higher_Severity_vs_Non_SjD = Higher_Severity - Non_SjD,   
                                 levels = design)

fit2 <- contrasts.fit(fit, contrasting)
fit2 <- eBayes(fit2)
tf_result_late <- topTable(fit2, coef = "Higher_Severity_vs_Lower_Severity", number = Inf, adjust.method = "BH")
tf_result_early <- topTable(fit2, coef = "Lower_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")
tf_result_drastic <- topTable(fit2, coef = "Higher_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")

# early results -----------------------------------------------------------

#early upregulated tfs

sig_tfs_early <- subset(tf_result_early, adj.P.Val < 0.05)
sorted_sig_early <- sig_tfs_early[order(-sig_tfs_early$logFC), ]
top_tfs_early <- rownames(sorted_sig_early)[1:min(10, nrow(sig_tfs_early))]

heatmap_matrix <- activity_matrix[top_tfs_early, ]
condition_nolate <- condition[!condition %in% c("Higher_Severity")]
matrix_nolate <- heatmap_matrix[, condition != "Higher_Severity"]
sorted_matrix_nolate <- matrix_nolate[, order(condition_nolate == "Lower_Severity", condition_nolate == "Non_SjD")]
heatmap_anno <- data.frame(Condition = condition_nolate, row.names = colnames(matrix_nolate))

heat1 <- pheatmap(sorted_matrix_nolate, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_nolate,
                  filename = "output/11_viper_output/tf_up_onset.pdf",
                  width = 8,
                  height = 6)
#early downregulated tfs

sorted_sig_early <- sig_tfs_early[order(sig_tfs_early$logFC), ]
top_tfs_early <- rownames(sorted_sig_early)[1:min(10, nrow(sig_tfs_early))]

heatmap_matrix <- activity_matrix[top_tfs_early, ]
condition_nolate <- condition[!condition %in% c("Higher_Severity")]
matrix_nolate <- heatmap_matrix[, condition != "Higher_Severity"]
sorted_matrix_nolate <- matrix_nolate[, order(condition_nolate == "Lower_Severity", condition_nolate == "Non_SjD")]
heatmap_anno <- data.frame(Condition = condition_nolate, row.names = colnames(matrix_nolate))

heat2 <- pheatmap(sorted_matrix_nolate, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_nolate,
                  filename = "output/11_viper_output/tf_dn_onset.pdf",
                  width = 8,
                  height = 6)
# Late results ------------------------------------------------------------

#late upregulated tfs

sig_tfs_late <- subset(tf_result_late, adj.P.Val < 0.05)
sorted_sig_late <- sig_tfs_late[order(-sig_tfs_late$logFC), ]
top_tfs_late <- rownames(sorted_sig_late)[1:min(10, nrow(sig_tfs_late))]

heatmap_matrix <- activity_matrix[top_tfs_late, ]
condition_nonon <- condition[!condition %in% c("Non_SjD")]
matrix_nonon <- heatmap_matrix[, condition != "Non_SjD"]
sorted_matrix_nonon <- matrix_nonon[, order(condition_nonon == "Higher_Severity", condition_nonon == "Lower_Severity")]
heatmap_anno <- data.frame(Condition = condition_nonon, row.names = colnames(matrix_nonon))

heat3 <- pheatmap(sorted_matrix_nonon, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_nonon,
                  filename = "output/11_viper_output/tf_up_prog.pdf",
                  width = 8,
                  height = 6)
#late downregulated tfs

sorted_sig_late <- sig_tfs_late[order(sig_tfs_late$logFC), ]
top_tfs_late <- rownames(sorted_sig_late)[1:min(10, nrow(sig_tfs_late))]

heatmap_matrix <- activity_matrix[top_tfs_late, ]
condition_nonon <- condition[!condition %in% c("Non_SjD")]
matrix_nonon <- heatmap_matrix[, condition != "Non_SjD"]
sorted_matrix_nonon <- matrix_nonon[, order(condition_nonon == "Higher_Severity", condition_nonon == "Lower_Severity")]
heatmap_anno <- data.frame(Condition = condition_nonon, row.names = colnames(matrix_nonon))

heat4 <- pheatmap(sorted_matrix_nonon, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_nonon,
                  filename = "output/11_viper_output/tf_dn_prog.pdf",
                  width = 8,
                  height = 6)

# comparison --------------------------------------------------------------
sig_tfs_drastic <- subset(tf_result_drastic, adj.P.Val < 0.05)

sig_tfs_early_up <- subset(sig_tfs_early, logFC > 0)
sig_tfs_early_dn <- subset(sig_tfs_early, logFC < 0)
sig_tfs_late_up <- subset(sig_tfs_late, logFC > 0)
sig_tfs_late_dn <- subset(sig_tfs_late, logFC < 0)
sig_tfs_drastic_up <- subset(sig_tfs_drastic, logFC > 0)
sig_tfs_drastic_dn <- subset(sig_tfs_drastic, logFC < 0)

compare_viper_up <- list("Lower Severity" = rownames(sig_tfs_early_up), "Higher Severity" = rownames(sig_tfs_late_up))
compare_viper_dn <- list("Lower Severity" = rownames(sig_tfs_early_dn), "Higher Severity" = rownames(sig_tfs_late_dn))
compare_viper_earlyuplatedn <- list("Lower Severity" = rownames(sig_tfs_early_up), "Higher Severity" = rownames(sig_tfs_late_dn))
compare_viper_earlydnlateup <- list("Lower Severity" = rownames(sig_tfs_early_dn), "Higher Severity" = rownames(sig_tfs_late_up))

compare_viper_up_all <- list("Lower vs Non" = rownames(sig_tfs_early_up), "Higher vs Lower" = rownames(sig_tfs_late_up), "Higher vs Non" = rownames(sig_tfs_drastic_up))
compare_viper_dn_all <- list("Lower vs Non" = rownames(sig_tfs_early_dn), "Higher vs Lower" = rownames(sig_tfs_late_dn), "Higher vs Non" = rownames(sig_tfs_drastic_dn))

ggVennDiagram(compare_viper_up, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Overactive TFs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/11_viper_output/overactive_venn.pdf", width = 8, height = 6, useDingbats = FALSE)

ggVennDiagram(compare_viper_dn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Underactive TFs in SjD Groups") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/11_viper_output/underactive_venn.pdf", width = 8, height = 6, useDingbats = FALSE)

ggVennDiagram(compare_viper_earlyuplatedn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "TFs up in Lower vs Non and down in Higher vs Lower, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggVennDiagram(compare_viper_earlydnlateup, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "TFs down in Lower vs Non and up in Higher vs Lower, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))


ggVennDiagram(compare_viper_up_all, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Overactive TFs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggVennDiagram(compare_viper_dn_all, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Underactive TFs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

venn_obj <- Venn(compare_viper_dn_all)
region_data <- process_region_data(venn_obj)
print(region_data$name)

# early_onset_only <- region_data$item[region_data$name == "Late"][[1]]
# early_symbols <- bitr(early_onset_only, fromType="ENTREZID", toType="SYMBOL", OrgDb=org.Hs.eg.db)
# print(early_symbols)

# violin plots ------------------------------------------------------------

#Violin plot for stat1
p_early <- tf_result_early["STAT1", "adj.P.Val"]
p_late <- tf_result_late["STAT1", "adj.P.Val"]
p_drastic <- tf_result_drastic["STAT1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
  p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["STAT1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_stat1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  ) + labs(title = "Stat1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/11_viper_output/violin_stat1.pdf", plot = violin_stat1, width = 6, height = 6, useDingbats = FALSE)


#Violin plot for irf1
p_early <- tf_result_early["IRF1", "adj.P.Val"]
p_late <- tf_result_late["IRF1", "adj.P.Val"]
p_drastic <- tf_result_drastic["IRF1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["IRF1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_irf1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Irf1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/11_viper_output/violin_irf1.pdf", plot = violin_irf1, width = 6, height = 6, useDingbats = FALSE)


#Violin plot for IRF2
p_early <- tf_result_early["IRF2", "adj.P.Val"]
p_late <- tf_result_late["IRF2", "adj.P.Val"]
p_drastic <- tf_result_drastic["IRF2", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["IRF2", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_irf2 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Irf2") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/11_viper_output/violin_irf2.pdf", plot = violin_irf2, width = 6, height = 6, useDingbats = FALSE)

#Violin plot for RFXAP
p_early <- tf_result_early["RFXAP", "adj.P.Val"]
p_late <- tf_result_late["RFXAP", "adj.P.Val"]
p_drastic <- tf_result_drastic["RFXAP", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["RFXAP", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_RFXAP <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Rfxap") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/11_viper_output/violin_RFXAP.pdf", plot = violin_RFXAP, width = 6, height = 6, useDingbats = FALSE)



#Violin plot for SPI1
p_early <- tf_result_early["SPI1", "adj.P.Val"]
p_late <- tf_result_late["SPI1", "adj.P.Val"]
p_drastic <- tf_result_drastic["SPI1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["SPI1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_SPI1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Spi1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/11_viper_output/violin_SPI1.pdf", plot = violin_SPI1, width = 6, height = 6, useDingbats = FALSE)

#Violin plot for NFKB
p_early <- tf_result_early["NFKB", "adj.P.Val"]
p_late <- tf_result_late["NFKB", "adj.P.Val"]
p_drastic <- tf_result_drastic["NFKB", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["NFKB", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_NFKB <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Nfkb") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/11_viper_output/violin_NFKB.pdf", plot = violin_NFKB, width = 6, height = 6, useDingbats = FALSE)

#DOWN PLOTS

#Violin plot for SP1
p_early <- tf_result_early["SP1", "adj.P.Val"]
p_late <- tf_result_late["SP1", "adj.P.Val"]
p_drastic <- tf_result_drastic["SP1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["SP1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_SP1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Sp1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/11_viper_output/violin_SP1.pdf", plot = violin_SP1, width = 6, height = 6, useDingbats = FALSE)

#Violin plot for PPARA
p_early <- tf_result_early["PPARA", "adj.P.Val"]
p_late <- tf_result_late["PPARA", "adj.P.Val"]
p_drastic <- tf_result_drastic["PPARA", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["PPARA", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_PPARA <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Ppara") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/11_viper_output/violin_PPARA.pdf", plot = violin_PPARA, width = 6, height = 6, useDingbats = FALSE)

#Violin plot for NFIA
p_early <- tf_result_early["NFIA", "adj.P.Val"]
p_late <- tf_result_late["NFIA", "adj.P.Val"]
p_drastic <- tf_result_drastic["NFIA", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["NFIA", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_NFIA <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Nfia") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/11_viper_output/violin_NFIA.pdf", plot = violin_NFIA, width = 6, height = 6, useDingbats = FALSE)

#Violin plot for CREM
p_early <- tf_result_early["CREM", "adj.P.Val"]
p_late <- tf_result_late["CREM", "adj.P.Val"]
p_drastic <- tf_result_drastic["CREM", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["CREM", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_CREM <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Crem") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/11_viper_output/violin_CREM.pdf", plot = violin_CREM, width = 6, height = 6, useDingbats = FALSE)

#Violin plot for ATF4
p_early <- tf_result_early["ATF4", "adj.P.Val"]
p_late <- tf_result_late["ATF4", "adj.P.Val"]
p_drastic <- tf_result_drastic["ATF4", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["ATF4", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_ATF4 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Atf4") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/11_viper_output/violin_ATF4.pdf", plot = violin_ATF4, width = 6, height = 6, useDingbats = FALSE)


#Violin plot for MYOCD
p_early <- tf_result_early["MYOCD", "adj.P.Val"]
p_late <- tf_result_late["MYOCD", "adj.P.Val"]
p_drastic <- tf_result_drastic["MYOCD", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["MYOCD", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_MYOCD <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Myocd") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/11_viper_output/violin_MYOCD.pdf", plot = violin_MYOCD, width = 6, height = 6, useDingbats = FALSE)


# volcano plots -----------------------------------------------------------

#early volcano plot
tf_result_early <- tf_result_early %>% 
  mutate(Activity = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
tf_result_early$Activity <- factor(tf_result_early$Activity, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_tf_early <- ggplot(data = tf_result_early, aes(x = logFC, y = -log10(adj.P.Val), color = Activity)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 
ggsave("output/11_viper_output/volcano_early.pdf", plot = volcano_tf_early, width = 8, height = 6, useDingbats = FALSE)

#Higher_Severity volcano plot
tf_result_late <- tf_result_late %>% 
  mutate(Activity = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
tf_result_late$Activity <- factor(tf_result_late$Activity, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_tf_late <- ggplot(data = tf_result_late, aes(x = logFC, y = -log10(adj.P.Val), color = Activity)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() 
ggsave("output/11_viper_output/volcano_late.pdf", plot = volcano_tf_late, width = 8, height = 6, useDingbats = FALSE)




