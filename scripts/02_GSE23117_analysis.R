# -------------------------------------------------------------------------
#Title: Analysis of GEO SjD and nonSjD HGU133 GSE23117 Microarray data
#Author: Oliver Kim
# Load in and clean data-------------------------------------------------------------------------

source("scripts/00_libraries.R")

#load in .CEL files
cel_folder <- "data/raw/GSE23117_RAW"
cel_files <- list.celfiles(cel_folder, full.names = TRUE)

#read in, normalize, and annotate files
raw_data <- read.celfiles(cel_files)
expression_set <- oligo::rma(raw_data)
expression_set <- annotateEset(expression_set, hgu133plus2.db)

# streamlined prefiltering ------------------------------------------------

anno_df <- fData(expression_set)

#description column
desc_col_name <- "GENENAME"

desc_text <- anno_df[[desc_col_name]]

# Breakdown logical conditions
is_na_or_empty   <- is.na(anno_df$SYMBOL) | anno_df$SYMBOL == ""
is_unmapped_dash <- anno_df$SYMBOL == "---" | desc_text == "---"
is_pseudo_or_ace <- grepl("uncharacterized|pseudogene", desc_text, ignore.case = TRUE)

# Master mask logic
valid_gene_mask <- !is_na_or_empty & !is_unmapped_dash & !is_pseudo_or_ace
eset_filtered   <- expression_set[valid_gene_mask, ]
eset_garbage <- expression_set[!valid_gene_mask, ]

# Probe Collapsing by Highest Mean Signal
expr_mat     <- exprs(eset_filtered)
gene_symbols <- fData(eset_filtered)$SYMBOL
probe_means  <- rowMeans(expr_mat)

selected_probes <- tapply(seq_along(gene_symbols), gene_symbols, function(idx) {
  idx[which.max(probe_means[idx])]
})

anno_final <- eset_filtered[as.vector(selected_probes), ]

#Validation that the prefiltering is actually doing what we think it does
print("Prefiltering Tests")
cat(sprintf("Initial Total Probes: %d\n", nrow(expression_set)))
cat(sprintf("NA or empty symbols: %d\n", sum(is_na_or_empty, na.rm = TRUE)))
cat(sprintf("Unmapped ('---') entries: %d\n", sum(is_unmapped_dash & !is_na_or_empty, na.rm = TRUE)))
cat(sprintf("Pseudogenes / AceView entries: %d\n", sum(is_pseudo_or_ace & !is_na_or_empty & !is_unmapped_dash, na.rm = TRUE)))
cat(sprintf("Total Probes Masked Out: %d\n", sum(!valid_gene_mask)))
cat(sprintf("Probes Retained Post-Masking: %d\n", nrow(eset_filtered)))
cat(sprintf("Redundant multi-mapping probes cut: %d\n", nrow(eset_filtered) - nrow(anno_final)))
cat(sprintf("Final Unique Gene Count (anno_final): %d\n", nrow(anno_final)))

saveRDS(anno_final, file = "data_intermediate/02_anno_final_gse23117.rds")

# PCA for sample clustering validation ------------------------------------------------

gse23117condition <- c(
  "Advanced SS", "Advanced SS",
  "Non-SS Control", "Non-SS Control", "Non-SS Control", "Non-SS Control",
  "GSM569477",
  "Early SS", "Early SS", "Early SS", "Early SS", "Early SS",
  "Moderate SS", "Moderate SS", "Moderate SS"
)

gse23117batch <- c("B1", "B1",
                   "B2", "B2", "B2", "B2",
                   "B1",
                   "B2", "B2",
                   "B1", "B1", "B1",
                   "B2",
                   "B1", "B1")

mat <- exprs(anno_final)
top_genes <- head(order(apply(mat, 1, var, na.rm = TRUE), decreasing = TRUE), 1000)
pca_res <- prcomp(t(mat[top_genes, ]), scale. = TRUE)

percent_var <- pca_res$sdev^2 / sum(pca_res$sdev^2) * 100

pca_df <- data.frame(
  Sample = rownames(pca_res$x),
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  Condition = gse23117condition,
  Batch = gse23117batch
)

pcaplot1 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition, shape = Batch)) +
  geom_point(size = 5) +
  geom_text_repel(
    data = subset(pca_df, Condition == "GSM569477"),
    aes(label = "GSM569477"),
    color = "black",
    size = 5,
    nudge_x = 5,                
    nudge_y = -15,                
    min.segment.length = 0,       
    segment.color = "black",
    segment.size = 1,          
    box.padding = 0.3,
    point.padding = 0.4,          
    show.legend = FALSE
  ) +
  theme_minimal() +
  labs(
    x = paste0("PC1: ", round(percent_var[1], 1), "% variance"),
    y = paste0("PC2: ", round(percent_var[2], 1), "% variance"),
    title = "PCA of GSE23117 samples"
  )
  
ggsave("output/02_gse23117_output/pca_gse23117.png", plot = pcaplot1, dpi = 600, width = 8, height = 6)


# check sex of samples through MAS5 detection of x and y linked probes --------------------------
#read in cel folder through affy as oligo does not calculate MaS5 detection calls
affy_raw <- ReadAffy(celfile.path = cel_folder)

#run mas5 algorithm + normalization
mas5_data <- mas5(affy_raw)

#build expression matrix of signals
mas5_expr <- exprs(mas5_data)

#run detection call algorithm and build expression matrix of result (present, marginal, absent)
mas5_calls <- exprs(mas5calls(affy_raw))

#clean sample names of .CEL
clean_names <- sub("\\.CEL(\\.gz)?$", "", colnames(mas5_expr), ignore.case = TRUE)
colnames(mas5_expr) <- clean_names
colnames(mas5_calls) <- clean_names

# prepare probe-level data -------------------------------------------

#make lookup table of probe IDs and corresponding gene
probe_map <- tibble::tribble(
  ~ProbeID,         ~Gene,
  "224588_at",      "XIST",
  "221728_x_at",    "XIST",
  "227671_at",      "XIST",
  "214218_s_at",    "XIST",
  "224590_at",      "XIST",
  "224589_at",      "XIST",
  "243712_at",      "XIST",
  "201909_at",      "RPS4Y1",
  "205000_at",      "DDX3Y",
  "1570360_s_at",   "DDX3Y",
  "1570359_at",     "DDX3Y",
  "205001_s_at",    "DDX3Y",
  "206700_s_at",    "KDM5D",
  "204410_at",      "EIF1AY",
  "204409_s_at",    "EIF1AY"
) %>%
  mutate(Label = paste(Gene, ProbeID))

#subset expression matrix to the sex linked probes, reformat data and join with calls
df_probes <- as.data.frame(mas5_expr[probe_map$ProbeID, ]) %>%
  tibble::rownames_to_column("ProbeID") %>%
  pivot_longer(-ProbeID, names_to = "Sample", values_to = "Signal") %>%
  left_join(
    as.data.frame(mas5_calls[probe_map$ProbeID, ]) %>%
      tibble::rownames_to_column("ProbeID") %>%
      pivot_longer(-ProbeID, names_to = "Sample", values_to = "Call"),
    by = c("ProbeID", "Sample")
  ) %>%
  left_join(probe_map, by = "ProbeID") %>%
  mutate(
    Detected = Call == "P",
    Sample = factor(Sample),
    Gene = factor(Gene, levels = c("XIST", "RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY")),
    Label = factor(Label, levels = rev(probe_map$Label))
  )

#collapse probes to one gene, take call from the probe with greatest signal
#ungroups table after done
df_by_sample <- df_probes %>%
  group_by(Sample, Gene) %>%
  summarise(
    Signal = max(Signal),
    Detected = any(Detected),
    .groups = "drop"
  )

# True array-wide background: all probes on the chip called Absent/Marginal
is_undetected <- mas5_calls != "P"

#identify background range per sample
df_bg_sample <- data.frame(
  Sample = factor(colnames(mas5_expr), levels = levels(df_probes$Sample)),
  ymin = sapply(seq_len(ncol(mas5_expr)), function(i) quantile(mas5_expr[is_undetected[, i], i], 0.05)),
  ymax = sapply(seq_len(ncol(mas5_expr)), function(i) quantile(mas5_expr[is_undetected[, i], i], 0.95))
)

#identify background range for probes
bg_probe <- data.frame(
  xmin = quantile(mas5_expr[is_undetected], 0.05),
  xmax = quantile(mas5_expr[is_undetected], 0.95)
)

#generate filter for plot 2
bg_probe <- df_probes %>%
  filter(!Detected) %>%
  summarise(xmin = quantile(Signal, 0.05), xmax = quantile(Signal, 0.95))

#distinguish x and y gene colors
gene_colors <- c(
  "XIST"   = "#1f6fb2",
  "RPS4Y1" = "#b84a14",
  "DDX3Y"  = "#b84a14",
  "KDM5D"  = "#b84a14",
  "EIF1AY" = "#b84a14"
)

#distinguish gene shapes
gene_shapes <- c(
  "XIST"   = 21,
  "RPS4Y1" = 22,
  "DDX3Y"  = 24,
  "KDM5D"  = 23,
  "EIF1AY" = 25
)
# Standalone Figure 1: By Sample -------------------------------------
p_by_sample <- ggplot(
  df_by_sample,
  aes(
    x = Sample, y = Signal,
    color = Gene, shape = Gene,
    fill = ifelse(Detected, as.character(Gene), "white")
  )
) +
  geom_rect(
    data = df_bg_sample,
    aes(
      xmin = as.numeric(Sample) - 0.4,
      xmax = as.numeric(Sample) + 0.4,
      ymin = ymin, ymax = ymax
    ),
    fill = "grey88",
    inherit.aes = FALSE
  ) +
  geom_point(size = 3.5, stroke = 0.9) +
  scale_y_log10() +
  scale_color_manual(values = gene_colors) +
  scale_fill_manual(values = c(gene_colors, "white" = "white"), guide = "none") +
  scale_shape_manual(values = gene_shapes) +
  labs(
    title = "XIST vs. Y-linked markers by sample",
    caption = "Filled symbols, called Present; open symbols, called Absent or Marginal.",
    x = NULL, y = "MAS5 signal"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.title = element_blank()
  )

dir.create("output/02_gse23117_output", recursive = TRUE, showWarnings = FALSE)
ggsave("output/02_gse23117_output/sex_markers_by_sample.png",
       plot = p_by_sample, width = 7, height = 4.5, dpi = 600)

# Standalone Figure 2: By Probe Set ----------------------------------
p_by_probe <- ggplot(
  df_probes,
  aes(
    x = Signal, y = Label,
    color = Gene, shape = Gene,
    fill = ifelse(Detected, as.character(Gene), "white")
  )
) +
  geom_rect(
    data = bg_probe,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "grey88",
    inherit.aes = FALSE
  ) +
  geom_jitter(height = 0.15, width = 0, size = 2.5, stroke = 0.8, alpha = 0.8) +
  scale_x_log10() +
  scale_color_manual(values = gene_colors) +
  scale_fill_manual(values = c(gene_colors, "white" = "white"), guide = "none") +
  scale_shape_manual(values = gene_shapes) +
  labs(
    title = "Expression by probe set",
    caption = "Filled symbols, called Present; open symbols, called Absent or Marginal.",
    x = "MAS5 signal", y = NULL
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_blank()
  )

ggsave("output/02_gse23117_output/sex_markers_by_probe.png",
       plot = p_by_probe, width = 7, height = 5, dpi = 600)