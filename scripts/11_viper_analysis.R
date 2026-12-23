# -------------------------------------------------------------------------
#Title: Analysis of microarray data using VIPER 
#Author: Oliver Kim
# Dependencies ------------------------------------------------------------

source("scripts/00_libraries.R")
expr_batchcorrected <- readRDS("data_intermediate/06_expr_batchcorrected")
condition <- readRDS("data_intermediate/06_condition_vector.rds")

# script ------------------------------------------------------------------



#Load in the CollecTRI regulons
net <- readr::read_csv("https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv") %>%
  dplyr::rename(mor = weight) %>%
  dplyr::select(source, target, mor)
saveRDS(net, "collectri_human.rds")

#run VIPER using decoupleR
viper_result <- decoupleR::run_viper(mat = expr_batchcorrected,
  network = net,
  .source = "source",
  .target = "target",
  .mor = "mor",
  minsize = 5,
  pleiotropy = TRUE,
  verbose = FALSE)

write.csv(viper_result, "output/11_viper_output/viper_result.csv", row.names = FALSE)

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


pheno_data <- data.frame(group = factor(condition))

design <- model.matrix(~ 0 + ., data = pheno_data)

colnames(design) <- gsub("^group", "", colnames(design))

fit <- lmFit(activity_matrix, design)
contrasting <- makeContrasts(Lower_Severity_vs_Non_SjD = Lower_Severity - Non_SjD,  
                                 Higher_Severity_vs_Lower_Severity = Higher_Severity - Lower_Severity,       
                                 Higher_Severity_vs_Non_SjD = Higher_Severity - Non_SjD,   
                                 levels = design)

fit2 <- contrasts.fit(fit, contrasting)
fit2 <- eBayes(fit2)
tf_result_HighervsLower <- topTable(fit2, coef = "Higher_Severity_vs_Lower_Severity", number = Inf, adjust.method = "BH")
tf_result_LowervsNon <- topTable(fit2, coef = "Lower_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")
tf_result_HighervsNon <- topTable(fit2, coef = "Higher_Severity_vs_Non_SjD", number = Inf, adjust.method = "BH")


write.csv(tf_result_HighervsLower, "output/11_viper_output/viper_highervslower.csv", row.names = TRUE)
write.csv(tf_result_LowervsNon, "output/11_viper_output/viper_lowervsnon.csv", row.names = TRUE)
write.csv(tf_result_HighervsNon, "output/11_viper_output/viper_highervsnon.csv", row.names = TRUE)
# LowervsNon results -----------------------------------------------------------

#LowervsNon upregulated tfs

sig_tfs_LowervsNon <- subset(tf_result_LowervsNon, adj.P.Val < 0.05)
sorted_sig_LowervsNon <- sig_tfs_LowervsNon[order(-sig_tfs_LowervsNon$logFC), ]
top_tfs_LowervsNon <- rownames(sorted_sig_LowervsNon)[1:min(10, nrow(sig_tfs_LowervsNon))]

heatmap_matrix <- activity_matrix[top_tfs_LowervsNon, ]
condition_noHigher <- condition[!condition %in% c("Higher_Severity")]
matrix_noHigher <- heatmap_matrix[, condition != "Higher_Severity"]
sorted_matrix_noHigher <- matrix_noHigher[, order(condition_noHigher == "Lower_Severity", condition_noHigher == "Non_SjD")]
heatmap_anno <- data.frame(Condition = condition_noHigher, row.names = colnames(matrix_noHigher))

png(file = "output/11_viper_output/tf_up_LowervsNon.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

heat1 <- pheatmap(sorted_matrix_noHigher, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_noHigher)

dev.off()

#LowervsNon downregulated tfs

sorted_sig_LowervsNon <- sig_tfs_LowervsNon[order(sig_tfs_LowervsNon$logFC), ]
top_tfs_LowervsNon <- rownames(sorted_sig_LowervsNon)[1:min(10, nrow(sig_tfs_LowervsNon))]

heatmap_matrix <- activity_matrix[top_tfs_LowervsNon, ]
condition_noHigher <- condition[!condition %in% c("Higher_Severity")]
matrix_noHigher <- heatmap_matrix[, condition != "Higher_Severity"]
sorted_matrix_noHigher <- matrix_noHigher[, order(condition_noHigher == "Lower_Severity", condition_noHigher == "Non_SjD")]
heatmap_anno <- data.frame(Condition = condition_noHigher, row.names = colnames(matrix_noHigher))

png(file = "output/11_viper_output/tf_dn_LowervsNon.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

heat2 <- pheatmap(sorted_matrix_noHigher, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_noHigher)

dev.off()
# HighervsLower results ------------------------------------------------------------

#HighervsLower upregulated tfs

sig_tfs_HighervsLower <- subset(tf_result_HighervsLower, adj.P.Val < 0.05)
sorted_sig_HighervsLower <- sig_tfs_HighervsLower[order(-sig_tfs_HighervsLower$logFC), ]
top_tfs_HighervsLower <- rownames(sorted_sig_HighervsLower)[1:min(10, nrow(sig_tfs_HighervsLower))]

heatmap_matrix <- activity_matrix[top_tfs_HighervsLower, ]
condition_nonon <- condition[!condition %in% c("Non_SjD")]
matrix_nonon <- heatmap_matrix[, condition != "Non_SjD"]
sorted_matrix_nonon <- matrix_nonon[, order(condition_nonon == "Higher_Severity", condition_nonon == "Lower_Severity")]
heatmap_anno <- data.frame(Condition = condition_nonon, row.names = colnames(matrix_nonon))

png(file = "output/11_viper_output/tf_up_HighervsLower.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

heat3 <- pheatmap(sorted_matrix_nonon, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_nonon)

dev.off()

#HighervsLower downregulated tfs

sorted_sig_HighervsLower <- sig_tfs_HighervsLower[order(sig_tfs_HighervsLower$logFC), ]
top_tfs_HighervsLower <- rownames(sorted_sig_HighervsLower)[1:min(10, nrow(sig_tfs_HighervsLower))]

heatmap_matrix <- activity_matrix[top_tfs_HighervsLower, ]
condition_nonon <- condition[!condition %in% c("Non_SjD")]
matrix_nonon <- heatmap_matrix[, condition != "Non_SjD"]
sorted_matrix_nonon <- matrix_nonon[, order(condition_nonon == "Higher_Severity", condition_nonon == "Lower_Severity")]
heatmap_anno <- data.frame(Condition = condition_nonon, row.names = colnames(matrix_nonon))

png(file = "output/11_viper_output/tf_dn_HighervsLower.png", 
    width = 8, 
    height = 6, 
    units = "in", 
    res = 600)

heat4 <- pheatmap(sorted_matrix_nonon, 
                  scale = "row", 
                  clustering_method = "ward.D2", 
                  cluster_rows = TRUE,
                  cluster_cols = FALSE, 
                  annotation_col = heatmap_anno, 
                  show_colnames = FALSE,
                  show_rownames = TRUE,
                  annotation_colors = anno_colors_nonon)

dev.off()

# comparison --------------------------------------------------------------
sig_tfs_HighervsNon <- subset(tf_result_HighervsNon, adj.P.Val < 0.05)

sig_tfs_LowervsNon_up <- subset(sig_tfs_LowervsNon, logFC > 0)
sig_tfs_LowervsNon_dn <- subset(sig_tfs_LowervsNon, logFC < 0)
sig_tfs_HighervsLower_up <- subset(sig_tfs_HighervsLower, logFC > 0)
sig_tfs_HighervsLower_dn <- subset(sig_tfs_HighervsLower, logFC < 0)
sig_tfs_HighervsNon_up <- subset(sig_tfs_HighervsNon, logFC > 0)
sig_tfs_HighervsNon_dn <- subset(sig_tfs_HighervsNon, logFC < 0)

compare_viper_up <- list("Lower vs Non" = rownames(sig_tfs_LowervsNon_up), "Higher vs Lower" = rownames(sig_tfs_HighervsLower_up))
compare_viper_dn <- list("Lower vs Non" = rownames(sig_tfs_LowervsNon_dn), "Higher vs Lower" = rownames(sig_tfs_HighervsLower_dn))
compare_viper_LowerupHigherdn <- list("Lower Severity" = rownames(sig_tfs_LowervsNon_up), "Higher Severity" = rownames(sig_tfs_HighervsLower_dn))
compare_viper_LowerdnHigherup <- list("Lower Severity" = rownames(sig_tfs_LowervsNon_dn), "Higher Severity" = rownames(sig_tfs_HighervsLower_up))

compare_viper_up_all <- list("Lower vs Non" = rownames(sig_tfs_LowervsNon_up), "Higher vs Lower" = rownames(sig_tfs_HighervsLower_up), "Higher vs Non" = rownames(sig_tfs_HighervsNon_up))
compare_viper_dn_all <- list("Lower vs Non" = rownames(sig_tfs_LowervsNon_dn), "Higher vs Lower" = rownames(sig_tfs_HighervsLower_dn), "Higher vs Non" = rownames(sig_tfs_HighervsNon_dn))

ggVennDiagram(compare_viper_up, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Overactive TFs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/11_viper_output/overactive_venn.png", dpi = 600, width = 8, height = 6)

ggVennDiagram(compare_viper_dn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "Underactive TFs in SjD Groups, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("output/11_viper_output/underactive_venn.png", dpi = 600, width = 8, height = 6)

ggVennDiagram(compare_viper_LowerupHigherdn, label_alpha = 0, set_color = "black") + 
  scale_fill_gradient(low = "#F4FAFE", high = "#FF8849") +
  labs(title = "TFs up in Lower vs Non and down in Higher vs Lower, p.adj < 0.05") +
  scale_x_continuous(expand = expansion(mult = 0.3))+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggVennDiagram(compare_viper_LowerdnHigherup, label_alpha = 0, set_color = "black") + 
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

# violin plots ------------------------------------------------------------

#Violin plot for stat1
p_LowervsNon <- tf_result_LowervsNon["STAT1", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["STAT1", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["STAT1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
  p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["STAT1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_STAT1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_STAT1 <- violin_STAT1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_STAT1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "STAT1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                    plot.title.position = "plot")

ggsave("output/11_viper_output/violin_stat1.png", plot = violin_STAT1, dpi = 600, width = 6, height = 6)

#Violin plot for irf1
p_LowervsNon <- tf_result_LowervsNon["IRF1", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["IRF1", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["IRF1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["IRF1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_IRF1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_IRF1 <- violin_IRF1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_IRF1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "IRF1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                   plot.title.position = "plot")
ggsave("output/11_viper_output/violin_irf1.png", plot = violin_IRF1, dpi = 600, width = 6, height = 6)


#Violin plot for IRF2
p_LowervsNon <- tf_result_LowervsNon["IRF2", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["IRF2", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["IRF2", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["IRF2", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_IRF2 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_IRF2 <- violin_IRF2 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_IRF2, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "IRF2") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_irf2.png", plot = violin_IRF2, dpi = 600, width = 6, height = 6)

#Violin plot for RFXAP
p_LowervsNon <- tf_result_LowervsNon["RFXAP", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["RFXAP", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["RFXAP", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["RFXAP", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_RFXAP <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_RFXAP <- violin_RFXAP +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_RFXAP, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "RFXAP") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_RFXAP.png", plot = violin_RFXAP, dpi = 600, width = 6, height = 6)


#Violin plot for SPI1
p_LowervsNon <- tf_result_LowervsNon["SPI1", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["SPI1", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["SPI1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["SPI1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_SPI1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_SPI1 <- violin_SPI1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_SPI1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "SPI1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_SPI1.png", plot = violin_SPI1, dpi = 600, width = 6, height = 6)

#Violin plot for NFKB
p_LowervsNon <- tf_result_LowervsNon["NFKB", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["NFKB", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["NFKB", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["NFKB", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

y_max <- max(tf_for_violin$viper_activity_score)

violin_NFKB <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_NFKB <- violin_NFKB +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_NFKB, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "NFKB") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_NFKB.png", plot = violin_NFKB, dpi = 600, width = 6, height = 6)

#DOWN PLOTS

#Violin plot for SP1
p_LowervsNon <- tf_result_LowervsNon["SP1", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["SP1", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["SP1", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["SP1", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_SP1 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_SP1 <- violin_SP1 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_SP1, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "SP1") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_SP1.png", plot = violin_SP1, dpi = 600, width = 6, height = 6)

#Violin plot for PPARA
p_LowervsNon <- tf_result_LowervsNon["PPARA", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["PPARA", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["PPARA", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["PPARA", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_PPARA <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_PPARA <- violin_PPARA +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_PPARA, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "PPARA") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_PPARA.png", plot = violin_PPARA, dpi = 600, width = 6, height = 6)

#Violin plot for NFIA
p_LowervsNon <- tf_result_LowervsNon["NFIA", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["NFIA", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["NFIA", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["NFIA", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_NFIA <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_NFIA <- violin_NFIA +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_NFIA, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "NFIA") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_NFIA.png", plot = violin_NFIA, dpi = 600, width = 6, height = 6)

#Violin plot for CREM
p_LowervsNon <- tf_result_LowervsNon["CREM", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["CREM", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["CREM", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["CREM", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_CREM <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_CREM <- violin_CREM +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_CREM, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "CREM") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_CREM.png", plot = violin_CREM, dpi = 600, width = 6, height = 6)

#Violin plot for ATF4
p_LowervsNon <- tf_result_LowervsNon["ATF4", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["ATF4", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["ATF4", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["ATF4", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_ATF4 <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_ATF4 <- violin_ATF4 +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_ATF4, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "ATF4") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_ATF4.png", plot = violin_ATF4, dpi = 600, width = 6, height = 6)


#Violin plot for MYOCD
p_LowervsNon <- tf_result_LowervsNon["MYOCD", "adj.P.Val"]
p_HighervsLower <- tf_result_HighervsLower["MYOCD", "adj.P.Val"]
p_HighervsNon <- tf_result_HighervsNon["MYOCD", "adj.P.Val"]

limma_res_graph <- data.frame(group1 = c("Non_SjD", "Non_SjD", "Lower_Severity"), group2 = c("Lower_Severity", "Higher_Severity", "Higher_Severity"),
                              p.value = c(p_LowervsNon, p_HighervsNon, p_HighervsLower)
) %>% add_significance("p.value")

tf_for_violin <- as.data.frame(activity_matrix["MYOCD", ])
colnames(tf_for_violin)[1] = "viper_activity_score"
tf_for_violin$condition <- condition
violin_order <- c("Non_SjD", "Lower_Severity", "Higher_Severity")
tf_for_violin<- tf_for_violin %>% mutate(condition = factor(condition, levels = violin_order))

violin_MYOCD <- ggplot(tf_for_violin, aes(x = condition, y = viper_activity_score)) + geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 1) + theme_minimal()

violin_MYOCD <- violin_MYOCD +
  stat_pvalue_manual(
    data = limma_res_graph, 
    label = "p.value.signif", 
    y.position = max(layer_data(violin_MYOCD, i = 1)$y) + 0.5, 
    step.increase = 0.1
  )+ labs(title = "MYOCD") + theme(plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), 
                                  plot.title.position = "plot")

ggsave("output/11_viper_output/violin_MYOCD.png", plot = violin_MYOCD, dpi = 600, width = 6, height = 6)


# volcano plots -----------------------------------------------------------

#LowervsNon volcano plot
tf_result_LowervsNon <- tf_result_LowervsNon %>% 
  mutate(Activity = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
tf_result_LowervsNon$Activity <- factor(tf_result_LowervsNon$Activity, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_tf_LowervsNon <- ggplot(data = tf_result_LowervsNon, aes(x = logFC, y = -log10(adj.P.Val), color = Activity)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() + labs(title = "Lower-Severity vs Non SjD") + theme(plot.title = element_text(hjust = 0.5, size=18))
ggsave("output/11_viper_output/volcano_LowervsNon.png", plot = volcano_tf_LowervsNon, dpi = 600, width = 8, height = 6)

#Higher_Severity volcano plot
tf_result_HighervsLower <- tf_result_HighervsLower %>% 
  mutate(Activity = case_when(
    logFC > 0 & adj.P.Val < 0.05 ~ "Up", 
    logFC < 0 & adj.P.Val < 0.05 ~ "Down", 
    TRUE ~ "Not Significant"
  ))
tf_result_HighervsLower$Activity <- factor(tf_result_HighervsLower$Activity, 
                                   levels = c("Up", "Down", "Not Significant"))
volcano_tf_HighervsLower <- ggplot(data = tf_result_HighervsLower, aes(x = logFC, y = -log10(adj.P.Val), color = Activity)) +
  geom_point(alpha = 0.7) + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "lightgrey")) +
  theme_minimal() + labs(title = "Higher-Severity vs Lower-Severity") + theme(plot.title = element_text(hjust = 0.5, size=18))
ggsave("output/11_viper_output/volcano_HighervsLower.png", plot = volcano_tf_HighervsLower, dpi = 600, width = 8, height = 6)




