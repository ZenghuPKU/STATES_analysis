suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

base_dir <- "."
input_rds <- file.path(base_dir, "01_data", "states_MLG123_with_ring.rds")
output_dir <- file.path(base_dir, "03_cluster2")
cluster_file <- file.path(output_dir, "Cluster2_genes_k3.csv")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

inner_rings <- c("ring1_0_10um", "ring2_10_20um", "ring3_20_30um")
outer_rings <- c("ring4_30_40um", "ring5_40_50um", "outer_50um_plus")
label_levels <- c("MLG1", "MLG2", "MLG3")
desired_groups <- c(
  "MLG1_inner", "MLG2_inner", "MLG3_inner",
  "MLG1_outer", "MLG2_outer", "MLG3_outer"
)

cluster_table <- read.csv(
  cluster_file, check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot("Gene" %in% colnames(cluster_table))
selected_genes <- unique(cluster_table$Gene)
selected_genes <- selected_genes[!is.na(selected_genes) & selected_genes != ""]
stopifnot(length(selected_genes) > 0L)
writeLines(selected_genes, file.path(output_dir, "heatmap_cluster2_genes.txt"))

obj <- readRDS(input_rds)
stopifnot(inherits(obj, "Seurat"))
stopifnot(all(c("totalRNA", "rbRNA") %in% Assays(obj)))
meta <- obj@meta.data
required_cols <- c("type", "replicate", "label3", "ring_assignment")
stopifnot(all(required_cols %in% colnames(meta)))

meta$ring_group <- case_when(
  meta$ring_assignment %in% inner_rings ~ "inner",
  meta$ring_assignment %in% outer_rings ~ "outer",
  TRUE ~ NA_character_
)
valid_cells <- rownames(meta)[
  grepl("AD$", as.character(meta$type)) &
    as.character(meta$label3) %in% label_levels &
    !is.na(meta$ring_group)
]
stopifnot(length(valid_cells) > 0L)

total_counts <- GetAssayData(obj, assay = "totalRNA", layer = "counts")
rb_counts <- GetAssayData(obj, assay = "rbRNA", layer = "counts")
total_data <- GetAssayData(obj, assay = "totalRNA", layer = "data")
selected_genes <- selected_genes[
  selected_genes %in% rownames(total_counts) &
    selected_genes %in% rownames(rb_counts) &
    selected_genes %in% rownames(total_data)
]
stopifnot(length(selected_genes) > 0L)

# Match the reference: retain selected genes detected by totalRNA count >=1
# in more than 5% of all inner-ring AD MLG cells.
inner_cells_all <- valid_cells[meta[valid_cells, "ring_group"] == "inner"]
detected_fraction <- Matrix::rowSums(
  total_counts[selected_genes, inner_cells_all, drop = FALSE] >= 1
) / length(inner_cells_all)
genes_keep <- selected_genes[detected_fraction[selected_genes] > 0.05]
stopifnot(length(genes_keep) > 0L)
write.csv(
  data.frame(
    gene = selected_genes,
    inner_detected_fraction = unname(detected_fraction[selected_genes]),
    retained = selected_genes %in% genes_keep
  ),
  file.path(output_dir, "cluster2_gene_inner_expression_filter.csv"),
  row.names = FALSE
)

row_zscore_clip <- function(mat, limit = 1) {
  means <- rowMeans(mat, na.rm = TRUE)
  sds <- apply(mat, 1, sd, na.rm = TRUE)
  sds[!is.finite(sds) | sds == 0] <- 1
  z <- (mat - means) / sds
  z[!is.finite(z)] <- 0
  pmax(pmin(z, limit), -limit)
}

build_matrices <- function(cells_use) {
  md <- meta[cells_use, , drop = FALSE]
  md$group2 <- paste(as.character(md$label3), md$ring_group, sep = "_")

  total_avg <- matrix(
    NA_real_, nrow = length(genes_keep), ncol = length(desired_groups),
    dimnames = list(genes_keep, desired_groups)
  )
  te_avg <- total_avg
  cell_counts <- integer(length(desired_groups))
  names(cell_counts) <- desired_groups

  for (g in desired_groups) {
    cells_g <- rownames(md)[md$group2 == g]
    cell_counts[g] <- length(cells_g)
    if (length(cells_g) == 0L) next
    total_avg[, g] <- Matrix::rowMeans(
      total_data[genes_keep, cells_g, drop = FALSE]
    )
    total_sum <- Matrix::rowSums(
      total_counts[genes_keep, cells_g, drop = FALSE]
    )
    rb_sum <- Matrix::rowSums(
      rb_counts[genes_keep, cells_g, drop = FALSE]
    )
    te <- rb_sum / total_sum
    te[!is.finite(te)] <- NA_real_
    te_avg[, g] <- te
  }

  valid <- rowSums(is.na(total_avg)) == 0L & rowSums(is.na(te_avg)) == 0L
  list(
    total_raw = total_avg[valid, , drop = FALSE],
    te_raw = te_avg[valid, , drop = FALSE],
    total_z = row_zscore_clip(total_avg[valid, , drop = FALSE]),
    te_z = row_zscore_clip(te_avg[valid, , drop = FALSE]),
    cell_counts = cell_counts
  )
}

save_heatmap <- function(result, tag, title_prefix) {
  stopifnot(nrow(result$total_z) > 0L)
  group_info <- data.frame(
    ring_group = c(rep("inner", 3), rep("outer", 3)),
    label3 = rep(label_levels, 2),
    row.names = desired_groups,
    stringsAsFactors = FALSE
  )
  anno <- HeatmapAnnotation(
    df = group_info,
    col = list(
      ring_group = c(inner = "#1F77B4", outer = "#FF7F0E"),
      label3 = c(MLG1 = "#A1D99B", MLG2 = "#FC9272", MLG3 = "#9ECAE1")
    )
  )
  col_fun <- colorRamp2(c(-1, 0, 1), c("#2166ac", "#ffffff", "#b2182b"))

  ht_total <- Heatmap(
    result$total_z,
    name = "totalRNA_Z",
    col = col_fun,
    show_row_names = TRUE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_names_rot = 45,
    column_title = paste0(title_prefix, " totalRNA"),
    row_names_side = "left",
    border = TRUE,
    top_annotation = anno
  )
  ht_te <- Heatmap(
    result$te_z,
    name = "TE_Z",
    col = col_fun,
    show_row_names = FALSE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_names_rot = 45,
    column_title = paste0(title_prefix, " TE"),
    border = TRUE,
    top_annotation = anno
  )

  pdf(file.path(output_dir, paste0(tag, "_cluster2_totalRNA_TE_inner_outer.pdf")),
      width = 11, height = 8)
  draw(ht_total + ht_te, heatmap_legend_side = "right")
  dev.off()

  png(file.path(output_dir, paste0(tag, "_cluster2_totalRNA_TE_inner_outer.png")),
      width = 3300, height = 2400, res = 300)
  draw(ht_total + ht_te, heatmap_legend_side = "right")
  dev.off()

  export <- data.frame(
    gene = rownames(result$total_raw),
    result$total_raw,
    setNames(as.data.frame(result$te_raw), paste0("TE_", colnames(result$te_raw))),
    setNames(as.data.frame(result$total_z), paste0("totalRNA_Z_", colnames(result$total_z))),
    setNames(as.data.frame(result$te_z), paste0("TE_Z_", colnames(result$te_z))),
    check.names = FALSE
  )
  write.csv(
    export,
    file.path(output_dir, paste0(tag, "_cluster2_heatmap_matrix.csv")),
    row.names = FALSE
  )
  write.csv(
    data.frame(group = names(result$cell_counts), n_cells = result$cell_counts),
    file.path(output_dir, paste0(tag, "_group_cell_counts.csv")),
    row.names = FALSE
  )
}

result_all <- build_matrices(valid_cells)
save_heatmap(result_all, "allAD", "All AD")

for (rep_value in c("replicate1", "replicate2")) {
  rep_cells <- valid_cells[
    as.character(meta[valid_cells, "replicate"]) == rep_value
  ]
  result_rep <- build_matrices(rep_cells)
  save_heatmap(result_rep, rep_value, rep_value)
}

cat("Cluster2 genes selected:", length(selected_genes), "\n")
cat("Cluster2 genes retained after inner >5% filter:", length(genes_keep), "\n")
cat("Saved to:", output_dir, "\n")
