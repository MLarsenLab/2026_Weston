# -------------------------------------------------------------------------
#Title: Perform downstream analysis on CIBERSORTx output results
#Author: Oliver Kim
# Dependencies ------------------------------------------------------------

#Downloaded files from CIBERSORTx (results of both lm22 and custom matrices)
source("scripts/00_libraries.R")

ciberdata_lm22 <- read.csv("data/processed/Finalmix_lm22.csv")
ciberdata_msg <- read.csv("data/processed/Final_msg.csv")
# script ------------------------------------------------------------------
#cibersort was run on old ordering of samples
condition <- c(rep("Non_SjD", 6), 
               rep("Lower_Severity", 6), 
               rep("Non_SjD", 5), 
               rep("Lower_Severity", 7),
               rep("Higher_Severity", 3),
               rep("Lower_Severity", 7), 
               rep("Higher_Severity", 1),
               rep("Non_SjD", 6),
               rep("Lower_Severity", 1),
               rep("Higher_Severity", 1),
               rep("Lower_Severity", 3),
               rep("Non_SjD", 3),
               rep("Lower_Severity", 1),
               rep("Higher_Severity", 1),
               rep("Non_SjD", 2))
#factorize the condition vector so that the columns are ordered within themselves
condition_vec = factor(condition, levels = c("Non_SjD", "Lower_Severity", "Higher_Severity"))

#set the Condition column to the ordered vector factor
ciberdata_lm22$Condition <- condition_vec
ciberdata_msg$Condition <- condition_vec

#clean the data for the statistical analysis
clean_data_lm22 <- ciberdata_lm22 %>% dplyr::select(-P.value, -Correlation, -RMSE) %>%
  pivot_longer(cols = -c(Mixture, Condition), names_to = "Cell_Type", values_to = "Fraction") %>%
  group_by(Cell_Type) %>%
  ungroup() %>%
  mutate(Cell_Type = factor(Cell_Type))

clean_data_msg <- ciberdata_msg %>% dplyr::select(-P.value, -Correlation, -RMSE) %>%
  pivot_longer(cols = -c(Mixture, Condition), names_to = "Cell_Type", values_to = "Fraction") %>%
  group_by(Cell_Type) %>%
  ungroup() %>%
  mutate(Cell_Type = factor(Cell_Type))

#run wilcoxon rank test for each cell type running each comparison
stat_results_lm22 <- clean_data_lm22 %>%
  group_by(Cell_Type) %>%
  wilcox_test(Fraction ~ Condition) %>%
  ungroup() %>%
  adjust_pvalue(method = "fdr") %>%
  add_significance("p.adj") %>%
  add_xy_position(x = "Cell_Type", step.increase = 0.05)

stat_results_msg <- clean_data_msg %>%
  group_by(Cell_Type) %>%
  wilcox_test(Fraction ~ Condition) %>%
  ungroup() %>%
  adjust_pvalue(method = "fdr") %>%
  add_significance("p.adj") %>%
  add_xy_position(x = "Cell_Type", step.increase = 0.05)


#make cleaned names for cell type categories to improve graphing
clean_names <- c("acinar cell", "adult skeletal muscle myoblast", "B cell", "blood vessel endothelial cell",
                  "CD4+ helper T cell", "CD8+ alpha beta T cell", "dendritic cell", "endothelial cell of lymphatic vessel",
                 "fibroblast", "ionocyte", "keratinocyte", "macrophage", "mural cell", "myoepithelial cell",
                  "natural killer cell", "neutrophil", "plasma cell", "salivary gland glandular cell")

#make stacked barchart for each sample
sorted_bar <- clean_data_msg[order(clean_data_msg$Condition), ]
sorted_bar$Mixture <- factor(sorted_bar$Mixture, levels = unique(sorted_bar$Mixture))

#Extract one row per sample with x and y coordinates for the tile
anno_data <- unique(sorted_bar[, c("Mixture", "Condition")])
anno_data$y_pos <- -0.05  # Place tile just below the 0 baseline

#Plot with ggnewscale to allow two separate fill scales
stacked_bar <- ggplot(sorted_bar, aes(x = Mixture, y = Fraction, fill = Cell_Type)) +
  geom_col() +
  new_scale_fill() +
  geom_tile(
    data = anno_data, 
    aes(x = Mixture, y = y_pos, fill = Condition), 
    height = 0.05, 
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = anno_colors_full) +
  labs(y = "Relative Fraction", x = "Sample") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

ggsave("output/10_cibersort_analysis_output/stacked_barplot_cibersort.png", plot = stacked_bar, dpi = 600, width = 8, height = 6)

#Make boxplots representing each dataset

boxplot_lm22 <- ggboxplot(clean_data_lm22, x = "Cell_Type", y = "Fraction", color = "Condition", add = "jitter") + 
  labs(y = "Relative Fraction", x = "Immune Cell Cluster") + 
  stat_pvalue_manual(stat_results_lm22, label = "p.adj.signif", tip.length = 0.01, hide.ns = TRUE, bracket.nudge.y = -0.01) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(t = 5, r = 5, b = 15, l = 40, unit = "pt")
   ) + scale_color_manual(values = c("Non_SjD" = "#3182bd", "Lower_Severity" = "#fd8d3c", "Higher_Severity" = "#bd0026"))

ggsave("output/10_cibersort_analysis_output/ciber_boxplot_lm22.png", plot = boxplot_lm22, dpi = 600, width = 8, height = 6)

boxplot_msg <- ggboxplot(clean_data_msg, x = "Cell_Type", y = "Fraction", color = "Condition", add = "jitter") + 
  labs(y = "Relative Fraction", x = "MSG Cell Cluster") + scale_x_discrete(labels = clean_names) +
  stat_pvalue_manual(stat_results_msg, label = "p.adj.signif", tip.length = 0.01, hide.ns = TRUE, bracket.nudge.y = -0.01) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(t = 5, r = 5, b = 15, l = 40, unit = "pt")
  ) + scale_color_manual(values = c("Non_SjD" = "#3182bd", "Lower_Severity" = "#fd8d3c", "Higher_Severity" = "#bd0026"))

ggsave("output/10_cibersort_analysis_output/ciber_boxplot_msg.png", plot = boxplot_msg, dpi = 600, width = 8, height = 6)
