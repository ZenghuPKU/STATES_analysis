library(Matrix)
library(dplyr)
library(Seurat)
library(ggplot2)
library(ggridges)
library(viridis)
rm(list = ls())
project_dir <- Sys.getenv("WNN_PROJECT_DIR", "")
if (!nzchar(project_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)

  project_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
project_dir <- normalizePath(project_dir)
input_rds <- file.path(project_dir, "../states_WT_WNN_celltypes_identification.rds")
output_dir <- file.path(project_dir, "../07_TE_Distribution/results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

states <- readRDS(input_rds)

source(file.path(project_dir, "00_Analysis_config.R"))
celltype_colors <- colors_l3

totalRNA_matrix <- Seurat::GetAssayData(states, assay = "totalRNA", slot = "counts")
rbRNA_matrix <- Seurat::GetAssayData(states, assay = "rbRNA", slot = "counts")
metadata <- states@meta.data
totalRNA <- CreateSeuratObject(counts = totalRNA_matrix, meta.data = metadata)
rbRNA <- CreateSeuratObject(counts = rbRNA_matrix, meta.data = metadata)

common_cells <- intersect(rownames(totalRNA@meta.data), rownames(rbRNA@meta.data))
totalRNA <- subset(totalRNA, cells = common_cells)
rbRNA <- subset(rbRNA, cells = common_cells)

states_metadata <- states@meta.data[match(common_cells, rownames(states@meta.data)), ]
cell_labels_label3 <- states_metadata$states_wnn_alg1_label3

totalRNA_expr <- as.matrix(GetAssayData(totalRNA, slot = "counts"))
rbRNA_expr <- as.matrix(GetAssayData(rbRNA, slot = "counts"))
common_genes <- intersect(rownames(totalRNA_expr), rownames(rbRNA_expr))
totalRNA_expr <- totalRNA_expr[common_genes, ]
rbRNA_expr <- rbRNA_expr[common_genes, ]

totalRNA_total_counts <- colSums(totalRNA_expr)
rbRNA_total_counts <- colSums(rbRNA_expr)
translation_efficiency <- rbRNA_total_counts / totalRNA_total_counts
translation_efficiency[is.na(translation_efficiency) | is.infinite(translation_efficiency)] <- 0

cor_df_label3 <- data.frame(
  Cell = common_cells,
  CellType = cell_labels_label3,
  Translation_Efficiency = translation_efficiency
)
cor_df_label3 <- subset(cor_df_label3, CellType != "Mix")
cor_df_label3 <- subset(cor_df_label3, CellType != "TEGLU Mix")

celltype_means_label3 <- cor_df_label3 %>%
  group_by(CellType) %>%
  summarise(mean_TE = mean(Translation_Efficiency)) %>%
  arrange(mean_TE)
celltype_levels_label3 <- celltype_means_label3$CellType

pdf("translation_efficiency_density_by_celltype_label3.pdf", width = 9, height = 14)
ggplot(cor_df_label3, aes(x = Translation_Efficiency, y = factor(CellType, levels = celltype_levels_label3), fill = CellType)) +
  geom_density_ridges(scale = 1.8, alpha = 0.8) +
  scale_y_discrete(expand = expansion(mult = c(0, 0.4))) +
  scale_x_continuous(
    limits = c(min(cor_df_label3$Translation_Efficiency), max(cor_df_label3$Translation_Efficiency)),
    breaks = seq(0, max(cor_df_label3$Translation_Efficiency), by = 0.05)
  ) +
  scale_fill_manual(values = celltype_colors) +
  theme_minimal() +
  labs(title = "TE Distribution Each Cell(Label3)",
       x = "TE_cell_mean",
       y = "Cell Type") +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.ticks = element_line(),
    axis.ticks.length = unit(0.2, "cm")
  )
dev.off()

eps <- 1e-12
ordered_ct <- celltype_levels_label3

if (length(ordered_ct) >= 2) {
  adj_pairs <- data.frame(
    CellType1 = head(ordered_ct, -1),
    CellType2 = tail(ordered_ct, -1),
    stringsAsFactors = FALSE
  )

  pair_res <- lapply(seq_len(nrow(adj_pairs)), function(i) {
    ct1 <- adj_pairs$CellType1[i]
    ct2 <- adj_pairs$CellType2[i]

    te1 <- cor_df_label3$Translation_Efficiency[cor_df_label3$CellType == ct1]
    te2 <- cor_df_label3$Translation_Efficiency[cor_df_label3$CellType == ct2]

    tt <- suppressWarnings(
      t.test(te1, te2, alternative = "two.sided", var.equal = FALSE)
    )

    mean1 <- mean(te1)
    mean2 <- mean(te2)
    med1  <- median(te1)
    med2  <- median(te2)

    log2FC_2_vs_1 <- log2((mean2 + eps) / (mean1 + eps))

    direction <- ifelse(
      mean2 > mean1,
      paste0(ct2, " > ", ct1),
      paste0(ct1, " > ", ct2)
    )

    data.frame(
      CellType1          = ct1,
      CellType2          = ct2,
      n1                 = length(te1),
      n2                 = length(te2),
      mean_TE_1          = mean1,
      mean_TE_2          = mean2,
      median_TE_1        = med1,
      median_TE_2        = med2,
      log2FC_mean_2_vs_1 = log2FC_2_vs_1,
      Direction          = direction,
      t_statistic        = unname(tt$statistic),
      df                 = unname(tt$parameter),
      p_value            = tt$p.value,
      stringsAsFactors   = FALSE
    )
  })

  pair_df <- do.call(rbind, pair_res)

  pair_df$Adjusted_p_value <- p.adjust(pair_df$p_value, method = "BH")

  pair_df$Signif <- cut(
    pair_df$Adjusted_p_value,
    breaks = c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
    labels = c("****", "***", "**", "*", "ns")
  )

  write.csv(
    pair_df,
    file = "TE_adjacent_pairs_label3_welch_ttest.csv",
    row.names = FALSE
  )

  cat("\nAdjacent-pair Welch t-test (label3) summary:\n")
  print(pair_df)
}
