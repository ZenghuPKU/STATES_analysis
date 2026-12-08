library(Matrix)
library(dplyr)
library(Seurat)
library(ggplot2)
library(viridis)
library(circlize)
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

totalRNA_matrix <- Seurat::GetAssayData(states, assay = "totalRNA", slot = "counts")
rbRNA_matrix <- Seurat::GetAssayData(states, assay = "rbRNA", slot = "counts")
metadata <- states@meta.data
totalRNA <- CreateSeuratObject(counts = totalRNA_matrix, meta.data = metadata)
rbRNA <- CreateSeuratObject(counts = rbRNA_matrix, meta.data = metadata)
common_cells <- intersect(rownames(totalRNA@meta.data), rownames(rbRNA@meta.data))
totalRNA <- subset(totalRNA, cells = common_cells)
rbRNA <- subset(rbRNA, cells = common_cells)
totalRNA_expr <- as.matrix(GetAssayData(totalRNA, slot = "counts"))
rbRNA_expr <- as.matrix(GetAssayData(rbRNA, slot = "counts"))
common_genes <- intersect(rownames(totalRNA_expr), rownames(rbRNA_expr))
totalRNA_expr <- totalRNA_expr[common_genes, ]
rbRNA_expr <- rbRNA_expr[common_genes, ]
totalRNA_total <- colSums(totalRNA_expr)
rbRNA_total <- colSums(rbRNA_expr)
translation_efficiency <- rbRNA_total / totalRNA_total
translation_efficiency[is.na(translation_efficiency) | is.infinite(translation_efficiency)] <- 0

states_sub <- subset(states, subset = `protocol.replicate` == "STATES-C1")
common_cells_c1 <- intersect(rownames(states_sub@meta.data), rownames(states@meta.data))
states_sub <- subset(states_sub, cells = common_cells_c1)

states_sub@meta.data$spatial_x <- as.numeric(as.character(states@meta.data[common_cells_c1, "column"]))
states_sub@meta.data$spatial_y <- as.numeric(as.character(states@meta.data[common_cells_c1, "row"]))
states_sub@meta.data$spatial_x <- max(states_sub@meta.data$spatial_x, na.rm = TRUE) - states_sub@meta.data$spatial_x
states_sub@meta.data$Translation_Efficiency <- translation_efficiency[rownames(states_sub@meta.data)]

plot_data_te <- states_sub@meta.data[!is.na(states_sub@meta.data$spatial_x) &
                                     !is.na(states_sub@meta.data$spatial_y) &
                                     !is.na(states_sub@meta.data$Translation_Efficiency), ]

inferno_colors <- viridis::inferno(256)

te_range <- quantile(plot_data_te$Translation_Efficiency, probs = c(0.1, 0.9), na.rm = TRUE)

p1 <- ggplot(plot_data_te, aes(x = spatial_x, y = spatial_y, color = Translation_Efficiency)) +
  geom_point(size = 0.25) +
  scale_color_viridis(
    option = "C",
    direction = -1,
    limits = te_range,
    oob = scales::squish,
    name = "TE"
  ) +
  coord_fixed() +
  theme_classic() +
  labs(title = "Original TE", x = "Column", y = "Row") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )
p1

ggsave("TE_Spatial_map.pdf", p1, width = 6, height = 5)
