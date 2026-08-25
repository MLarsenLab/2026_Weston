# -------------------------------------------------------------------------
#Title: Perform downstream analysis on CIBERSORTx output results
#Author: Oliver Kim, REU Student in the Larsen Lab
#Date: 7/24/26
#R version: 4.5.1
#Description: 

#Input files: 
#Output files: 
#Resources consulted:

#All code has been assessed for quality, modified and cleaned up to minimize redundancies, 
#and verified for performance by myself, with infrmative comments included on what each component
#of the script does and why it was included

# script ------------------------------------------------------------------

source("scripts/00_libraries.R")

ciberdata <- read.csv("data/processed/Finalmix_lm22.csv")

#set the conditions for comparisons
#the ordering of the vector simply follows the order of the merged2 matrix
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

#for full scale analysis, the conditions remain the same other than merging the SjD subgroups
broader_condition <- c(rep("Non_SjD", 6), 
                       rep("SjD", 6), 
                       rep("Non_SjD", 5), 
                       rep("SjD", 7),
                       rep("SjD", 3),
                       rep("SjD", 7), 
                       rep("SjD", 1),
                       rep("Non_SjD", 6),
                       rep("SjD", 5),
                       rep("Non_SjD", 3),
                       rep("SjD", 2),
                       rep("Non_SjD", 2))

#factorize the condition vector so that the columns are ordered within themselves
condition_vec = factor(condition, levels = c("Non_SjD", "Lower_Severity", "Higher_Severity"))

#set the Condition column to the ordered vector factor
ciberdata$Condition <- condition_vec

#clean the data for the statistical analysis
clean_data <- ciberdata %>% dplyr::select(-P.value, -Correlation, -RMSE) %>%
  pivot_longer(cols = -c(Mixture, Condition), names_to = "Cell_Type", values_to = "Fraction") %>%
  group_by(Cell_Type) %>%
  ungroup() %>%
  mutate(Cell_Type = factor(Cell_Type))

#run wilcoxon rank test for each cell type running each comparison
stat_results <- clean_data %>%
  group_by(Cell_Type) %>%
  wilcox_test(Fraction ~ Condition) %>%
  adjust_pvalue(method = "fdr") %>%
  add_significance("p.adj") %>%
  add_xy_position(x = "Cell_Type", step.increase = 0.05)

# #make cleaned names for cell type categories to improve graphing
# clean_names <- c("acinar cell", "adult skeletal muscle myoblast", "B cell", "blood vessel endothelial cell",
#                  "CD4+ helper T cell", "CD8+ alpha beta T cell", "dendritic cell", "endothelial cell of lymphatic vessel",
#                  "fibroblast", "ionocyte", "keratinocyte", "macrophage", "mural cell", "myoepithelial cell",
#                  "natural killer cell", "neutrophil", "plasma cell", "salivary gland glandular cell")

#make stacked barchart for each sample
sorted_bar <- clean_data[order(clean_data$Condition), ]
sorted_bar$Mixture <- factor(sorted_bar$Mixture, levels = unique(sorted_bar$Mixture))

# 2. Extract one row per sample with x and y coordinates for the tile
anno_data <- unique(sorted_bar[, c("Mixture", "Condition")])
anno_data$y_pos <- -0.05  # Place tile just below the 0 baseline

# 3. Plot with ggnewscale to allow two separate fill scales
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
  labs(y = "Relative Fraction", x = "Sample", title = "CIBERSORTx Deconvoluted Cell Fractions per Sample") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

stacked_bar

ggsave("output/10_cibersort_analysis_output/stacked_barplot_cibersort.pdf", plot = stacked_bar, width = 8, height = 6, useDingbats = FALSE)

#this code makes three separate, mostly identical plots that bold certain names for presentation slides
boxplot1 <- ggboxplot(clean_data, x = "Cell_Type", y = "Fraction", color = "Condition", add = "jitter") + 
  labs(y = "Relative Fraction", x = "Cell Cluster") + 
  stat_pvalue_manual(stat_results, label = "p.adj.signif", tip.length = 0.01, hide.ns = TRUE, bracket.nudge.y = -0.01) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(t = 5, r = 5, b = 15, l = 40, unit = "pt")
   ) + scale_color_manual(values = c("Non_SjD" = "#3182bd", "Lower_Severity" = "#fd8d3c", "Higher_Severity" = "#bd0026"))
ggsave("output/10_cibersort_analysis_output/nobold_ciber_boxplot.pdf", plot = boxplot1, width = 8, height = 6, useDingbats = FALSE)

# + scale_x_discrete(labels = clean_names) 


# Presentation exclusive annotation code ----------------------------------


#With bolded titles for presentation
# stat_result_sig <- stat_results %>% filter(p.adj.signif != "ns") %>% filter(group2 == "Lower_Severity") %>% pull(Cell_Type)
# clus_order <- levels(factor(clean_data$Cell_Type))
# label_faces <- ifelse(clus_order %in% stat_result_sig, "bold", "plain")

# boxplot2 <- ggboxplot(clean_data, x = "Cell_Type", y = "Fraction", color = "Condition", add = "jitter") + 
#   labs(y = "Relative Fraction", x = "MSG Cell Cluster", title = "CIBERSORTx Deconvoluted Cell Fractions") + 
#   stat_pvalue_manual(stat_results, label = "p.adj.signif", tip.length = 0.01, hide.ns = TRUE, bracket.nudge.y = -0.01) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1, face = label_faces),
#     plot.margin = margin(t = 5, r = 5, b = 15, l = 40, unit = "pt")
#   ) + scale_x_discrete(labels = clean_names)
# ggsave("output/10_cibersort_analysis_output/bold_onset_ciber_boxplot.pdf", plot = boxplot2, width = 8, height = 6, useDingbats = FALSE)
# 
# #With other bolded titles for presentation
# stat_result_sig <- stat_results %>% filter(p.adj.signif != "ns") %>% filter(group2 == "Higher_Severity") %>% pull(Cell_Type)
# clus_order <- levels(factor(clean_data$Cell_Type))
# label_faces <- ifelse(clus_order %in% stat_result_sig, "bold", "plain")
# 
# boxplot3 <- ggboxplot(clean_data, x = "Cell_Type", y = "Fraction", color = "Condition", add = "jitter") + 
#   labs(y = "Relative Fraction", x = "MSG Cell Cluster", title = "CIBERSORTx Deconvoluted Cell Fractions") + 
#   stat_pvalue_manual(stat_results, label = "p.adj.signif", tip.length = 0.01, hide.ns = TRUE, bracket.nudge.y = -0.01) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1, face = label_faces),
#     plot.margin = margin(t = 5, r = 5, b = 15, l = 40, unit = "pt")
#   )+
#   scale_x_discrete(labels = clean_names)
# ggsave("output/10_cibersort_analysis_output/bold_prog_ciber_boxplot.pdf", plot = boxplot3, width = 8, height = 6, useDingbats = FALSE)