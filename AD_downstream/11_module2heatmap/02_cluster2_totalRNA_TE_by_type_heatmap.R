.libPaths(c(
  "/media/zenglab/result/lingyuan2/WNN_AD_final/04_plaque/R_library",
  "/home/lingyuan2/R/x86_64-pc-linux-gnu-library/4.4",
  .libPaths()
))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(svglite)
})

publication_font_reference <- "Liberation Sans"
publication_font <- "sans"

base_dir <- "/media/zenglab/result/lingyuan2/WNN_AD_final"
input_rds <- file.path(base_dir, "01_data", "states_MLG123_with_ring.rds")
output_dir <- file.path(base_dir, "03_cluster2")
gene_file <- file.path(output_dir, "Cluster2_genes_k3.csv")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

type_order <- c("4mWT", "8mWT", "14mWT", "4mAD", "8mAD", "14mAD")
label3_keep <- c("MLG1", "MLG2", "MLG3")

gene_table <- read.csv(gene_file, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot("Gene" %in% colnames(gene_table))
selected_genes <- unique(gene_table$Gene)
selected_genes <- selected_genes[!is.na(selected_genes) & nzchar(selected_genes)]
stopifnot(length(selected_genes) > 0L)

obj <- readRDS(input_rds)
stopifnot(inherits(obj, "Seurat"))
stopifnot(all(c("totalRNA", "rbRNA") %in% Assays(obj)))
meta <- obj@meta.data
stopifnot(all(c("type", "label3") %in% colnames(meta)))

cells_use <- rownames(meta)[
  as.character(meta$type) %in% type_order &
    as.character(meta$label3) %in% label3_keep
]
stopifnot(length(cells_use) > 0L)

total_counts <- GetAssayData(obj, assay = "totalRNA", layer = "counts")
total_data <- GetAssayData(obj, assay = "totalRNA", layer = "data")
rb_counts <- GetAssayData(obj, assay = "rbRNA", layer = "counts")

available <- Reduce(intersect, list(
  selected_genes,
  rownames(total_counts),
  rownames(total_data),
  rownames(rb_counts)
))
genes_keep <- selected_genes[selected_genes %in% available]
missing_genes <- setdiff(selected_genes, genes_keep)
stopifnot(length(genes_keep) > 0L)

total_avg <- matrix(
  NA_real_, nrow = length(genes_keep), ncol = length(type_order),
  dimnames = list(genes_keep, type_order)
)
te_avg <- total_avg
cell_counts <- setNames(integer(length(type_order)), type_order)

for (tp in type_order) {
  cells_tp <- cells_use[as.character(meta[cells_use, "type"]) == tp]
  cell_counts[tp] <- length(cells_tp)
  if (length(cells_tp) == 0L) next

  total_avg[, tp] <- Matrix::rowMeans(
    total_data[genes_keep, cells_tp, drop = FALSE]
  )
  total_sum <- Matrix::rowSums(
    total_counts[genes_keep, cells_tp, drop = FALSE]
  )
  rb_sum <- Matrix::rowSums(
    rb_counts[genes_keep, cells_tp, drop = FALSE]
  )
  te <- rb_sum / total_sum
  te[!is.finite(te)] <- NA_real_
  te_avg[, tp] <- te
}

valid <- rowSums(is.na(total_avg)) == 0L & rowSums(is.na(te_avg)) == 0L
total_avg <- total_avg[valid, , drop = FALSE]
te_avg <- te_avg[valid, , drop = FALSE]
stopifnot(nrow(total_avg) > 0L)

row_zscore_clip <- function(mat, limit = 1) {
  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0
  z[z > limit] <- limit
  z[z < -limit] <- -limit
  z
}

total_z <- row_zscore_clip(total_avg, 1)
te_z <- row_zscore_clip(te_avg, 1)

write.csv(
  data.frame(
    gene = rownames(total_avg),
    total_avg,
    setNames(as.data.frame(te_avg), paste0("TE_", colnames(te_avg))),
    check.names = FALSE
  ),
  file.path(output_dir, "Cluster2_totalRNA_TE_by_type_raw_matrix.csv"),
  row.names = FALSE
)
write.csv(total_z, file.path(output_dir, "Cluster2_totalRNA_by_type_Z.csv"))
write.csv(te_z, file.path(output_dir, "Cluster2_TE_by_type_Z.csv"))
write.csv(
  data.frame(type = names(cell_counts), n_cells = unname(cell_counts)),
  file.path(output_dir, "Cluster2_by_type_cell_counts.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    gene = selected_genes,
    present_in_totalRNA_and_rbRNA = selected_genes %in% genes_keep,
    retained_complete_six_types = selected_genes %in% rownames(total_avg)
  ),
  file.path(output_dir, "Cluster2_by_type_gene_status.csv"),
  row.names = FALSE
)

col_fun <- colorRamp2(c(-1, 0, 1), c("#2166ac", "#ffffff", "#b2182b"))
ht_total <- Heatmap(
  total_z,
  name = "totalRNA_Z",
  col = col_fun,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 6, fontfamily = publication_font),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 8, fontfamily = publication_font),
  column_title = "Cluster2 genes\n(MLG1/2/3, totalRNA by type, Z)",
  column_title_gp = gpar(fontsize = 10, fontface = "bold", fontfamily = publication_font),
  row_names_side = "left",
  border = TRUE,
  heatmap_legend_param = list(
    title_gp = gpar(fontfamily = publication_font, fontsize = 8),
    labels_gp = gpar(fontfamily = publication_font, fontsize = 7)
  )
)
ht_te <- Heatmap(
  te_z,
  name = "TE_Z",
  col = col_fun,
  show_row_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 8, fontfamily = publication_font),
  column_title = "Cluster2 genes\n(MLG1/2/3, TE by type, Z)",
  column_title_gp = gpar(fontsize = 10, fontface = "bold", fontfamily = publication_font),
  border = TRUE,
  heatmap_legend_param = list(
    title_gp = gpar(fontfamily = publication_font, fontsize = 8),
    labels_gp = gpar(fontfamily = publication_font, fontsize = 7)
  )
)
ht <- ht_total + ht_te

pdf_file <- file.path(output_dir, "Cluster2_totalRNA_TE_by_type_Z_heatmap.pdf")
svg_file <- file.path(output_dir, "Cluster2_totalRNA_TE_by_type_Z_heatmap.svg")
png_file <- file.path(output_dir, "Cluster2_totalRNA_TE_by_type_Z_heatmap.png")
pdf(
  pdf_file, width = 7, height = 8,
  family = publication_font, useDingbats = FALSE
)
draw(ht, heatmap_legend_side = "right")
dev.off()
svglite::svglite(
  svg_file, width = 7, height = 8,
  system_fonts = list(sans = publication_font_reference)
)
draw(ht, heatmap_legend_side = "right")
dev.off()
png(png_file, width = 4200, height = 4800, res = 600, type = "cairo")
draw(ht, heatmap_legend_side = "right")
dev.off()

cat("Selected genes:", length(selected_genes), "\n")
cat("Available genes:", length(genes_keep), "\n")
cat("Genes plotted:", nrow(total_z), "\n")
cat("Missing genes:", paste(missing_genes, collapse = ","), "\n")
print(cell_counts)
cat("Saved:", pdf_file, "\n")
cat("Saved:", svg_file, "\n")
cat("Saved:", png_file, "\n")
