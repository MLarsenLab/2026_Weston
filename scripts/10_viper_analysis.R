# -------------------------------------------------------------------------
#Title: VIPER analysis
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/16/26
#R version: 4.5.1
#Description: 

#Input files: 
#Output files: 
#Resources consulted:

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with informative comments included on what each component
#of the script does and why it was included

# script ------------------------------------------------------------------


source("scripts/00_libraries.R")


#build the network using doRothEa
data(dorothea_hs, package = "dorothea")

#filter by confidence levels
network <- dorothea_hs %>% 
  filter(confidence %in% c("A", "B", "C"))

#run VIPER using decoupleR
viper_result <- decoupleR::run_viper(mat = expr_batchcorrected, 
  network = network, .source = "tf", .target = "target", .mor = "mor",              
  minsize = 5, pleiotropy = TRUE, verbose = FALSE)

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
contrasting <- makeContrasts(EarlyInter_vs_nonSjD = EarlyInter - nonSjD,  
                                 Late_vs_EarlyInter = Late - EarlyInter,       
                                 Late_vs_nonSjD = Late - nonSjD,   
                                 levels = design)

fit2 <- contrasts.fit(fit, contrasting)
fit2 <- eBayes(fit2)
tf_result_late <- topTable(fit2, coef = "Late_vs_EarlyInter", number = Inf, adjust.method = "BH")
tf_result_early <- topTable(fit2, coef = "EarlyInter_vs_nonSjD", number = Inf, adjust.method = "BH")
tf_result_drastic <- topTable(fit2, coef = "Late_vs_nonSjD", number = Inf, adjust.method = "BH")




# early results -----------------------------------------------------------

sig_tfs_early <- subset(tf_result_early, adj.P.Val < 0.05)
sorted_sig_early <- sig_tfs_early[order(-sig_tfs_early$logFC), ]
top_tfs_early <- rownames(sorted_sig_early)[1:min(10, nrow(sig_tfs_early))]

heatmap_matrix <- activity_matrix[top_tfs_early, ]
condition_nolate <- condition[!condition %in% c("Late")]
matrix_nolate <- heatmap_matrix[, condition != "Late"]
sorted_matrix_nolate <- matrix_nolate[, order(condition_nolate == "EarlyInter", condition_nolate == "nonSjD")]
heatmap_anno <- data.frame(Condition = condition_nolate, row.names = colnames(matrix_nolate))

heat1 <- pheatmap(sorted_matrix_nolate, scale = "row", clustering_method = "ward.D2", cluster_rows = TRUE,
           cluster_cols = FALSE, annotation_col = heatmap_anno, show_colnames = TRUE)

ggsave("output/10_viper_output/tf_up_onset.pdf", plot = heat1, width = 7, height = 6, useDingbats = FALSE)


sorted_sig_early <- sig_tfs_early[order(sig_tfs_early$logFC), ]
top_tfs_early <- rownames(sorted_sig_early)[1:min(10, nrow(sig_tfs_early))]

heatmap_matrix <- activity_matrix[top_tfs_early, ]
condition_nolate <- condition[!condition %in% c("Late")]
matrix_nolate <- heatmap_matrix[, condition != "Late"]
sorted_matrix_nolate <- matrix_nolate[, order(condition_nolate == "EarlyInter", condition_nolate == "nonSjD")]
heatmap_anno <- data.frame(Condition = condition_nolate, row.names = colnames(matrix_nolate))

heat2 <- pheatmap(sorted_matrix_nolate, scale = "row", clustering_method = "ward.D2", cluster_rows = TRUE,
         cluster_cols = FALSE, annotation_col = heatmap_anno, show_colnames = TRUE)

ggsave("output/10_viper_output/tf_dn_onset.pdf", plot = heat2, width = 7, height = 6, useDingbats = FALSE)



# Late results ------------------------------------------------------------


sig_tfs_late <- subset(tf_result_late, adj.P.Val < 0.05)
sorted_sig_late <- sig_tfs_late[order(-sig_tfs_late$logFC), ]
top_tfs_late <- rownames(sorted_sig_late)[1:min(10, nrow(sig_tfs_late))]

heatmap_matrix <- activity_matrix[top_tfs_late, ]
condition_nonon <- condition[!condition %in% c("nonSjD")]
matrix_nonon <- heatmap_matrix[, condition != "nonSjD"]
sorted_matrix_nonon <- matrix_nonon[, order(condition_nonon == "Late", condition_nonon == "EarlyInter")]
heatmap_anno <- data.frame(Condition = condition_nonon, row.names = colnames(matrix_nonon))

heat3 <- pheatmap(sorted_matrix_nonon, scale = "row", clustering_method = "ward.D2", cluster_rows = TRUE,
         cluster_cols = FALSE, annotation_col = heatmap_anno, show_colnames = TRUE)

ggsave("output/10_viper_output/tf_up_prog.pdf", plot = heat3, width = 7, height = 6, useDingbats = FALSE)


sorted_sig_late <- sig_tfs_late[order(sig_tfs_late$logFC), ]
top_tfs_late <- rownames(sorted_sig_late)[1:min(10, nrow(sig_tfs_late))]

heatmap_matrix <- activity_matrix[top_tfs_late, ]
condition_nonon <- condition[!condition %in% c("nonSjD")]
matrix_nonon <- heatmap_matrix[, condition != "nonSjD"]
sorted_matrix_nonon <- matrix_nonon[, order(condition_nonon == "Late", condition_nonon == "EarlyInter")]
heatmap_anno <- data.frame(Condition = condition_nonon, row.names = colnames(matrix_nonon))

heat4 <- pheatmap(sorted_matrix_nonon, scale = "row", clustering_method = "ward.D2", cluster_rows = TRUE,
         cluster_cols = FALSE, annotation_col = heatmap_anno, show_colnames = TRUE)

ggsave("output/10_viper_output/tf_dn_prog.pdf", plot = heat4, width = 7, height = 6, useDingbats = FALSE)


# comparison --------------------------------------------------------------

sig_tfs_early_up <- subset(sig_tfs_early, logFC > 0)
sig_tfs_early_dn <- subset(sig_tfs_early, logFC < 0)
sig_tfs_late_up <- subset(sig_tfs_late, logFC > 0)
sig_tfs_late_dn <- subset(sig_tfs_late, logFC < 0)

compare_viper_up <- list("Early" = rownames(sig_tfs_early_up), "Late" = rownames(sig_tfs_late_up))
compare_viper_dn <- list("Early" = rownames(sig_tfs_early_dn), "Late" = rownames(sig_tfs_late_dn))
compare_viper_earlyuplatedn <- list("Early" = rownames(sig_tfs_early_up), "Late" = rownames(sig_tfs_late_dn))
compare_viper_earlydnlateup <- list("Early" = rownames(sig_tfs_early_dn), "Late" = rownames(sig_tfs_late_up))


ggVennDiagram(compare_viper_up, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Overactive TFs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggVennDiagram(compare_viper_dn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Underactive TFs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggVennDiagram(compare_viper_earlyuplatedn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "TFs up in early and down in late, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggVennDiagram(compare_viper_earlydnlateup, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "TFs down in early and up in late, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))


# violin plots ------------------------------------------------------------


p_early <- tf_result_early["STAT2", "adj.P.Val"]
p_late <- tf_result_late["STAT2", "adj.P.Val"]
p_drastic <- tf_result_drastic["STAT2", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
  p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for stat2
tf_for_violin <- as.data.frame(activity_matrix["STAT2", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_stat2 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  ) + labs(title = "Stat2") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")
ggsave("output/10_viper_output/violin_stat2.pdf", plot = violin_stat2, width = 6, height = 6, useDingbats = FALSE)



p_early <- tf_result_early["STAT1", "adj.P.Val"]
p_late <- tf_result_late["STAT1", "adj.P.Val"]
p_drastic <- tf_result_drastic["STAT1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for stat1
tf_for_violin <- as.data.frame(activity_matrix["STAT1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_stat1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Stat1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/10_viper_output/violin_stat1.pdf", plot = violin_stat1, width = 6, height = 6, useDingbats = FALSE)



p_early <- tf_result_early["IRF9", "adj.P.Val"]
p_late <- tf_result_late["IRF9", "adj.P.Val"]
p_drastic <- tf_result_drastic["IRF9", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")
#Violin plot for IRF9
tf_for_violin <- as.data.frame(activity_matrix["IRF9", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_irf9 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Irf9") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/10_viper_output/violin_irf9.pdf", plot = violin_irf9, width = 6, height = 6, useDingbats = FALSE)


p_early <- tf_result_early["SPI1", "adj.P.Val"]
p_late <- tf_result_late["SPI1", "adj.P.Val"]
p_drastic <- tf_result_drastic["SPI1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for spi1
tf_for_violin <- as.data.frame(activity_matrix["SPI1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_spi1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Spi1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/10_viper_output/violin_spi1.pdf", plot = violin_spi1, width = 6, height = 6, useDingbats = FALSE)




p_early <- tf_result_early["LYL1", "adj.P.Val"]
p_late <- tf_result_late["LYL1", "adj.P.Val"]
p_drastic <- tf_result_drastic["LYL1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for lyl1
tf_for_violin <- as.data.frame(activity_matrix["LYL1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_lyl1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Lyl1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/10_viper_output/violin_lyl1.pdf", plot = violin_lyl1, width = 6, height = 6, useDingbats = FALSE)




p_early <- tf_result_early["RFX5", "adj.P.Val"]
p_late <- tf_result_late["RFX5", "adj.P.Val"]
p_drastic <- tf_result_drastic["RFX5", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for rfx5
tf_for_violin <- as.data.frame(activity_matrix["RFX5", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_rfx5 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Rfx5") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/10_viper_output/violin_rfx5.pdf", plot = violin_rfx5, width = 6, height = 6, useDingbats = FALSE)

#DOWN PLOTS


p_early <- tf_result_early["PRDM14", "adj.P.Val"]
p_late <- tf_result_late["PRDM14", "adj.P.Val"]
p_drastic <- tf_result_drastic["PRDM14", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for prdm14
tf_for_violin <- as.data.frame(activity_matrix["PRDM14", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_prdm14 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Prdm14") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/10_viper_output/violin_prdm14.pdf", plot = violin_prdm14, width = 6, height = 6, useDingbats = FALSE)



p_early <- tf_result_early["SIX5", "adj.P.Val"]
p_late <- tf_result_late["SIX5", "adj.P.Val"]
p_drastic <- tf_result_drastic["SIX5", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for six5
tf_for_violin <- as.data.frame(activity_matrix["SIX5", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_six5 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Six5") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/10_viper_output/violin_six5.pdf", plot = violin_six5, width = 6, height = 6, useDingbats = FALSE)



p_early <- tf_result_early["FOXP1", "adj.P.Val"]
p_late <- tf_result_late["FOXP1", "adj.P.Val"]
p_drastic <- tf_result_drastic["FOXP1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for Foxp1
tf_for_violin <- as.data.frame(activity_matrix["FOXP1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_foxp1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Foxp1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/10_viper_output/violin_foxp1.pdf", plot = violin_foxp1, width = 6, height = 6, useDingbats = FALSE)



p_early <- tf_result_early["KLF5", "adj.P.Val"]
p_late <- tf_result_late["KLF5", "adj.P.Val"]
p_drastic <- tf_result_drastic["KLF5", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for klf5
tf_for_violin <- as.data.frame(activity_matrix["KLF5", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_klf5 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Klf5") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/10_viper_output/violin_klf5.pdf", plot = violin_klf5, width = 6, height = 6, useDingbats = FALSE)


p_early <- tf_result_early["GRHL2", "adj.P.Val"]
p_late <- tf_result_late["GRHL2", "adj.P.Val"]
p_drastic <- tf_result_drastic["GRHL2", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for grhl2
tf_for_violin <- as.data.frame(activity_matrix["GRHL2", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_grhl2 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Grhl2") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/10_viper_output/violin_grhl2.pdf", plot = violin_grhl2, width = 6, height = 6, useDingbats = FALSE)


p_early <- tf_result_early["ZEB2", "adj.P.Val"]
p_late <- tf_result_late["ZEB2", "adj.P.Val"]
p_drastic <- tf_result_drastic["ZEB2", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("nonSjD", "nonSjD", "EarlyInter"), group2 = c("EarlyInter", "Late", "Late"),
                              p.value = c(p_early, p_drastic, p_late)
) %>% add_significance("p.value")

#Violin plot for zeb2
tf_for_violin <- as.data.frame(activity_matrix["ZEB2", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("nonSjD", "EarlyInter", "Late")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_zeb2 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal() +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = y_max + 0.2, 
    step.increase = 0.1
  )+ labs(title = "Zeb2") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")
ggsave("output/10_viper_output/violin_zeb2.pdf", plot = violin_zeb2, width = 6, height = 6, useDingbats = FALSE)



# volcano plots -----------------------------------------------------------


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
ggsave("output/10_viper_output/volcano_early.pdf", plot = volcano_tf_early, width = 8, height = 6, useDingbats = FALSE)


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
ggsave("output/10_viper_output/volcano_late.pdf", plot = volcano_tf_late, width = 8, height = 6, useDingbats = FALSE)




