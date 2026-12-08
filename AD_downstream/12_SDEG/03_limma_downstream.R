suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(GO.db)
  library(VennDiagram)
  library(grid)
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
})

genes <- unique(read.csv("ring1-3_SDEG_totalRNA.csv")[[1]])
pig <- unique(scan("cellPIG.txt", what = "", quiet = TRUE))
z <- readRDS("14mAD_two_replicate_matrices.rds")$combined

rings <- c(
  "ring1_0_10um", "ring2_10_20um", "ring3_20_30um",
  "ring4_30_40um", "ring5_40_50um", "outer_50um_plus"
)
ring_labels <- c("ring1", "ring2", "ring3", "ring4", "ring5", "outer")

# Reconstruct the tested-gene universe from the same ring-specific count filter
# used in the limma script. This replaces the old dependency on Wilcoxon files.
tested <- unique(unlist(lapply(rings[1:3], function(ring_name) {
  ring_cells <- rownames(z$meta)[z$meta$ring_assignment == ring_name]
  rownames(z$counts)[
    Matrix::rowSums(z$counts[, ring_cells, drop = FALSE] >= 1) >= 10
  ]
})))

write.csv(data.frame(gene = genes), "ring1-3_SDEG_totalRNA_limma.csv", row.names = FALSE)
overlap <- intersect(genes, pig)
write.csv(data.frame(gene = overlap), "PIG_SDEG_overlap_genes.csv", row.names = FALSE)

# Keep the original one-sided hypergeometric-test formulation.
hypergeometric_p <- phyper(
  length(overlap) - 1,
  length(genes),
  length(tested) - length(genes),
  length(pig),
  lower.tail = FALSE
)
stats_text <- paste(
  sprintf("Total %d genes", length(tested)),
  sprintf("Hypergeometric test p-value = %.2e", hypergeometric_p),
  sep = "\n"
)
venn_plot <- draw.pairwise.venn(
  area1 = length(pig), area2 = length(genes), cross.area = length(overlap),
  category = c("PIG", "SDEG"), fill = c("#e06666", "#6287e0"),
  lty = "blank", cex = 2, cat.cex = 1.8,
  cat.pos = c(-20, 20), cat.dist = 0.05, scaled = TRUE
)
pdf("venn_with_stats.pdf", 6, 7)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(1, 8), "null"))))
grid.text(stats_text, vp = viewport(layout.pos.row = 1), gp = gpar(fontsize = 18))
grid.draw(gTree(children = venn_plot, vp = viewport(layout.pos.row = 2)))
dev.off()

# Display all five 10-um intervals plus the >50-um reference.
heatmap_genes <- intersect(
  genes,
  Reduce(intersect, list(rownames(z$data), rownames(z$counts), rownames(z$rb)))
)
totalRNA_mean <- TE_mean <- matrix(
  NA_real_, nrow = length(heatmap_genes), ncol = length(rings),
  dimnames = list(heatmap_genes, rings)
)
for (ring_name in rings) {
  cells <- rownames(z$meta)[z$meta$ring_assignment == ring_name]
  totalRNA_mean[, ring_name] <- Matrix::rowMeans(
    z$data[heatmap_genes, cells, drop = FALSE]
  )
  TE_mean[, ring_name] <- Matrix::rowSums(
    z$rb[heatmap_genes, cells, drop = FALSE]
  ) / Matrix::rowSums(z$counts[heatmap_genes, cells, drop = FALSE])
}
finite_gene <- rowSums(!is.finite(totalRNA_mean)) == 0 &
  rowSums(!is.finite(TE_mean)) == 0
totalRNA_mean <- totalRNA_mean[finite_gene, , drop = FALSE]
TE_mean <- TE_mean[finite_gene, , drop = FALSE]

totalRNA_z <- t(scale(t(totalRNA_mean)))
TE_z <- t(scale(t(TE_mean)))
totalRNA_z[!is.finite(totalRNA_z)] <- 0
TE_z[!is.finite(TE_z)] <- 0
colnames(totalRNA_z) <- colnames(TE_z) <- ring_labels

clustering <- hclust(dist(cbind(totalRNA_z, TE_z)), method = "ward.D2")
gene_cluster <- cutree(clustering, k = min(4, nrow(totalRNA_z)))
gene_order <- clustering$order
totalRNA_z <- totalRNA_z[gene_order, , drop = FALSE]
TE_z <- TE_z[gene_order, , drop = FALSE]
row_split <- factor(
  gene_cluster[rownames(totalRNA_z)],
  levels = sort(unique(gene_cluster))
)

write.csv(totalRNA_z, "totalRNA_zscore_matrix_14mAD_ring1-3SDEG.csv")
write.csv(TE_z, "TE_zscore_matrix_14mAD_ring1-3SDEG.csv")
write.csv(
  data.frame(gene = rownames(totalRNA_z), cluster = row_split),
  "totalRNA_TE_ring_gene_clusters_14mAD_ring1-3SDEG_split.csv",
  row.names = FALSE
)

color_function <- colorRamp2(c(-1, 0, 1), c("#2166ac", "#ffffff", "#b2182b"))
totalRNA_heatmap <- Heatmap(
  totalRNA_z, name = "totalRNA", col = color_function,
  show_row_names = TRUE, row_names_gp = gpar(fontsize = 6),
  cluster_rows = FALSE, cluster_columns = FALSE, column_names_rot = 45,
  column_title = "totalRNA (14mAD)", row_split = row_split,
  row_gap = unit(1.5, "mm"), border = TRUE
)
TE_heatmap <- Heatmap(
  TE_z, name = "TE", col = color_function,
  show_row_names = TRUE, row_names_gp = gpar(fontsize = 6),
  cluster_rows = FALSE, cluster_columns = FALSE, column_names_rot = 45,
  column_title = "TE (14mAD)", row_split = row_split,
  row_gap = unit(1.5, "mm"), border = TRUE
)
pdf("totalRNA_TE_ring_heatmap_14mAD_ring1-3SDEG_genelabel_split.pdf", 4, 8)
draw(totalRNA_heatmap + TE_heatmap, heatmap_legend_side = "right")
dev.off()

go_enrich <- function(query_genes, ontology) {
  symbols <- keys(org.Mm.eg.db, keytype = "SYMBOL")
  mapping <- suppressMessages(select(
    org.Mm.eg.db, keys = symbols, keytype = "SYMBOL",
    columns = c("GO", "ONTOLOGY")
  ))
  mapping <- unique(mapping[
    !is.na(mapping$GO) & mapping$ONTOLOGY == ontology,
    c("SYMBOL", "GO")
  ])
  universe <- unique(mapping$SYMBOL)
  query <- intersect(query_genes, universe)
  term_genes <- split(mapping$SYMBOL, mapping$GO)
  N <- length(universe)
  n <- length(query)
  result <- bind_rows(lapply(names(term_genes), function(go_id) {
    members <- unique(term_genes[[go_id]])
    k <- sum(query %in% members)
    M <- length(members)
    if (k == 0) return(NULL)
    data.frame(
      ID = go_id, Description = Term(GOTERM[[go_id]]),
      GeneRatio = paste0(k, "/", n), BgRatio = paste0(M, "/", N),
      pvalue = phyper(k - 1, M, N - M, n, lower.tail = FALSE),
      geneID = paste(intersect(query, members), collapse = "/"), Count = k
    )
  }))
  result$p.adjust <- p.adjust(result$pvalue, "BH")
  result$qvalue <- result$p.adjust
  result[result$pvalue < 0.05 & result$p.adjust < 0.05, ] |>
    arrange(p.adjust)
}

go_results <- setNames(
  lapply(c("BP", "MF", "CC"), function(ontology) go_enrich(genes, ontology)),
  c("BP", "MF", "CC")
)
for (ontology in names(go_results)) {
  write.csv(
    go_results[[ontology]],
    paste0("ring1-3_SDEG_totalRNA_GO_", ontology, ".csv"),
    row.names = FALSE
  )
}

process_go <- function(result, category) {
  if (nrow(result) == 0L) return(NULL)
  result |>
    arrange(p.adjust) |>
    slice_head(n = 5) |>
    separate(GeneRatio, into = c("GeneInTerm", "GeneInBackground"), sep = "/") |>
    mutate(
      GeneRatio = as.numeric(GeneInTerm) / as.numeric(GeneInBackground),
      pval_log = -log10(p.adjust),
      Category = category
    )
}
go_plot_data <- bind_rows(
  process_go(go_results$BP, "Biological Process"),
  process_go(go_results$MF, "Molecular Function"),
  process_go(go_results$CC, "Cellular Component")
) |>
  na.omit()
if (nrow(go_plot_data) > 0L) {
  category_order <- c(
    "Cellular Component", "Molecular Function", "Biological Process"
  )
  go_plot_data$Category <- factor(go_plot_data$Category, levels = category_order)
  go_plot_data <- bind_rows(lapply(category_order, function(category) {
    go_plot_data |>
      filter(Category == category) |>
      arrange(pval_log)
  }))
  go_plot_data$Description <- factor(
    go_plot_data$Description, levels = go_plot_data$Description
  )
  scale_factor <- max(go_plot_data$pval_log) / max(go_plot_data$GeneRatio)
  category_colors <- c(
    "Biological Process" = "#0F89CA",
    "Molecular Function" = "#FCA828",
    "Cellular Component" = "#74509C"
  )
  go_plot <- ggplot(go_plot_data, aes(y = Description)) +
    geom_col(aes(x = pval_log, fill = Category), alpha = 0.6) +
    geom_path(
      aes(x = GeneRatio * scale_factor, group = Category),
      color = "black", linewidth = 0.75
    ) +
    geom_point(
      aes(x = GeneRatio * scale_factor, fill = Category),
      shape = 21, color = "black", size = 3
    ) +
    scale_fill_manual(values = category_colors) +
    scale_x_continuous(
      name = "-log10(adjusted p-value)",
      sec.axis = sec_axis(~ . / scale_factor, name = "Gene Ratio")
    ) +
    labs(
      y = "", fill = "Category",
      title = "ring1-3 SDEG totalRNA GO Enrichment(14mAD)"
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      axis.text = element_text(color = "black", size = 12)
    )
  ggsave(
    "ring1-3_SDEG_totalRNA_GO_enrichment(14mAD).pdf",
    go_plot, width = 10, height = 4
  )
}

write.csv(
  data.frame(
    analysis = "limma_replicate_covariate",
    tested_genes = length(tested), SDEG = length(genes), PIG = length(pig),
    overlap = length(overlap), hypergeometric_p = hypergeometric_p,
    heatmap_genes = nrow(totalRNA_z)
  ),
  "analysis_summary.csv",
  row.names = FALSE
)
cat("Limma SDEG:", length(genes), "\n")
cat("PIG overlap:", length(overlap), "\n")
cat("Hypergeometric P:", format(hypergeometric_p, scientific = TRUE), "\n")
