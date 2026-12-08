suppressPackageStartupMessages({
  library(Matrix)
  library(limma)
  library(dplyr)
})

input_file <- "14mAD_two_replicate_matrices.rds"
z <- readRDS(input_file)$combined

rings <- c("ring1_0_10um", "ring2_10_20um", "ring3_20_30um")
outer <- "outer_50um_plus"
significant_results <- list()
comparison_summaries <- list()

for (ring_name in rings) {
  ring_cells <- rownames(z$meta)[z$meta$ring_assignment == ring_name]
  outer_cells <- rownames(z$meta)[z$meta$ring_assignment == outer]
  cells <- c(outer_cells, ring_cells)

  valid_gene <- Matrix::rowSums(
    z$counts[, ring_cells, drop = FALSE] >= 1
  ) >= 10
  genes <- rownames(z$counts)[valid_gene]

  metadata <- z$meta[cells, , drop = FALSE]
  metadata$group <- factor(
    ifelse(metadata$ring_assignment == ring_name, "ring", "outer"),
    levels = c("outer", "ring")
  )
  metadata$replicate_analysis <- factor(
    metadata$replicate_analysis,
    levels = c("replicate1", "replicate2")
  )

  design <- model.matrix(~ replicate_analysis + group, data = metadata)
  fit <- lmFit(as.matrix(z$data[genes, cells, drop = FALSE]), design)
  fit <- eBayes(fit)
  table_result <- topTable(
    fit, coef = "groupring", number = Inf, sort.by = "none"
  )
  table_result$gene <- rownames(table_result)

  mean_ring <- Matrix::rowMeans(z$data[genes, ring_cells, drop = FALSE])
  mean_outer <- Matrix::rowMeans(z$data[genes, outer_cells, drop = FALSE])

  result <- data.frame(
    gene = genes,
    ring = ring_name,
    type = "14mAD",
    model = "limma: expression ~ replicate + ring_group",
    n_ring = length(ring_cells),
    n_outer = length(outer_cells),
    mean_ring = mean_ring,
    mean_outer = mean_outer,
    delta_mean = mean_ring - mean_outer,
    log2FC = log2((mean_ring + 1e-6) / (mean_outer + 1e-6)),
    limma_coef = table_result[genes, "logFC"],
    AveExpr = table_result[genes, "AveExpr"],
    t = table_result[genes, "t"],
    p_value = table_result[genes, "P.Value"],
    padj = table_result[genes, "adj.P.Val"],
    B = table_result[genes, "B"],
    row.names = NULL
  )

  write.csv(
    result,
    paste0("totalRNA_limma_replicateAdjusted_14mAD_", ring_name, "_vs_outer.csv"),
    row.names = FALSE
  )

  significant_results[[ring_name]] <- result[
    result$padj < 0.05 & result$log2FC > 1,
    , drop = FALSE
  ]
  comparison_summaries[[ring_name]] <- data.frame(
    ring = ring_name,
    n_ring = length(ring_cells),
    n_outer = length(outer_cells),
    genes_tested = nrow(result),
    significant = nrow(significant_results[[ring_name]])
  )
  message(ring_name, ": ", nrow(significant_results[[ring_name]]), " significant")
}

sdeg_genes <- unique(unlist(lapply(significant_results, `[[`, "gene")))
write.csv(data.frame(gene = sdeg_genes), "ring1-3_SDEG_totalRNA.csv", row.names = FALSE)
write.csv(bind_rows(comparison_summaries), "limma_comparison_summary.csv", row.names = FALSE)
writeLines(
  c(
    "Model: normalized totalRNA expression ~ replicate + ring_group",
    "Gene filter: raw count >=1 in at least 10 cells in the tested ring",
    "SDEG: BH-adjusted p <0.05 and pooled mean-expression log2FC >1 in any of ring1-ring3 vs outer"
  ),
  "limma_method.txt"
)
cat("Limma SDEG union:", length(sdeg_genes), "\n")
