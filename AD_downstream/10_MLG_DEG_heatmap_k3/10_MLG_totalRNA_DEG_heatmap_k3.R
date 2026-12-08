rm(list = ls())
gc()
options(stringsAsFactors = FALSE)
set.seed(42)

k_clust  <- 3
prop_min <- 0.05
min_cells_grp <- 5
lfc_cut  <- 0.4
fdr_cut  <- 0.05
eps      <- 1e-6
max_logFC     <- 4
max_negLogFDR <- 50

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(matrixStats)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
})

code_dir <- Sys.getenv("WNN_CODE_DIR", "")
if (!nzchar(code_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)

  code_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
source(file.path(code_dir, "00_Runtime.R"))

out_dir <- file.path(code_dir, "../10_MLG_DEG_heatmap_k3", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)
input_rds <- public_rds
states <- readRDS(input_rds)
states <- subset(states, cells = colnames(states)[states$states_nn_alg1_label3 %in% c("MLG1", "MLG2", "MLG3")])
writeLines(input_rds, "input_rds.txt")
write.csv(as.data.frame(table(subtype = states$states_nn_alg1_label3, replicate = states$replicate, type = states$type)),
          "cell_counts.csv", row.names = FALSE)

meta <- states@meta.data

mlg_cts   <- c("MLG1", "MLG2", "MLG3")
cells_mlg <- rownames(meta)[meta$states_nn_alg1_label3 %in% mlg_cts]

length(cells_mlg)
table(meta[cells_mlg,"states_nn_alg1_label3"])

totalRNA_counts_all <- GetAssayData(states, assay = "totalRNA", slot = "counts")
rbRNA_counts_all    <- GetAssayData(states, assay = "rbRNA",    slot = "counts")
totalRNA_norm_all   <- GetAssayData(states, assay = "totalRNA", slot = "data")

totalRNA_counts_mlg <- totalRNA_counts_all[, cells_mlg, drop = FALSE]
rbRNA_counts_mlg    <- rbRNA_counts_all[,    cells_mlg, drop = FALSE]
totalRNA_norm_mlg   <- totalRNA_norm_all[,   cells_mlg, drop = FALSE]

common_genes <- Reduce(intersect, list(
  rownames(totalRNA_counts_mlg),
  rownames(rbRNA_counts_mlg),
  rownames(totalRNA_norm_mlg)
))
totalRNA_counts_mlg <- totalRNA_counts_mlg[common_genes, , drop = FALSE]
rbRNA_counts_mlg    <- rbRNA_counts_mlg[common_genes,    , drop = FALSE]
totalRNA_norm_mlg   <- totalRNA_norm_mlg[common_genes,   , drop = FALSE]

ct_vec <- meta[cells_mlg, "states_nn_alg1_label3"]
ct_vec <- droplevels(factor(ct_vec, levels = mlg_cts))

n_cells <- ncol(totalRNA_counts_mlg)
expr_ge1       <- totalRNA_counts_mlg >= 1
cell_count_ge1 <- Matrix::rowSums(expr_ge1)
prop_ge1       <- cell_count_ge1 / n_cells

genes_keep <- names(prop_ge1)[prop_ge1 >= prop_min]
message("Genes pass raw>=1 in ≥", prop_min*100, "% cells: ", length(genes_keep))

totalRNA_counts_mlg <- totalRNA_counts_mlg[genes_keep, , drop = FALSE]
rbRNA_counts_mlg    <- rbRNA_counts_mlg[genes_keep,    , drop = FALSE]
totalRNA_norm_mlg   <- totalRNA_norm_mlg[genes_keep,   , drop = FALSE]

cells_A <- cells_mlg[ct_vec == "MLG3"]
cells_B <- cells_mlg[ct_vec %in% c("MLG1","MLG2")]

cond_vec <- rep(NA_character_, length(cells_mlg))
names(cond_vec) <- cells_mlg
cond_vec[cells_A] <- "A"
cond_vec[cells_B] <- "B"
cond_vec <- cond_vec[!is.na(cond_vec)]
cond_vec <- factor(cond_vec, levels = c("B","A"))

cells_use_deg <- names(cond_vec)

message("DEG cell table:")
print(table(cond_vec))

total_deg <- totalRNA_norm_mlg[, cells_use_deg, drop = FALSE]

logfc_rna_vec <- numeric(length(genes_keep))
pval_rna_vec  <- numeric(length(genes_keep))
names(logfc_rna_vec) <- genes_keep
names(pval_rna_vec)  <- genes_keep

for (gn in genes_keep) {
  expr_g <- total_deg[gn, ]
  expr_A <- as.numeric(expr_g[cond_vec == "A"])
  expr_B <- as.numeric(expr_g[cond_vec == "B"])

  expr_A <- expr_A[!is.na(expr_A)]
  expr_B <- expr_B[!is.na(expr_B)]

  if (length(expr_A) >= min_cells_grp && length(expr_B) >= min_cells_grp) {
    logfc_rna_vec[gn] <- log2(mean(expr_A) + eps) - log2(mean(expr_B) + eps)
    pval_rna_vec[gn]  <- tryCatch(
      wilcox.test(expr_A, expr_B)$p.value,
      error = function(e) NA_real_
    )
  } else {
    logfc_rna_vec[gn] <- NA_real_
    pval_rna_vec[gn]  <- NA_real_
  }
}

deg_rna_df <- data.frame(
  Gene   = genes_keep,
  logFC  = logfc_rna_vec,
  pvalue = pval_rna_vec
) %>%
  filter(!is.na(logFC) & !is.na(pvalue)) %>%
  mutate(
    FDR       = p.adjust(pvalue, method = "BH"),
    negLogFDR = -log10(FDR + 1e-300),
    Sig = case_when(
      logFC >  lfc_cut & FDR < fdr_cut ~ "Up",
      logFC < -lfc_cut & FDR < fdr_cut ~ "Down",
      TRUE                             ~ "NS"
    )
  )

out_deg_csv <- file.path(out_dir, "totalRNA_DEG_MLG3_vs_MLG1_2.csv")
write.csv(deg_rna_df, out_deg_csv, row.names = FALSE)
message("DEG 写出：", out_deg_csv, "  (genes: ", nrow(deg_rna_df), ")")

if (nrow(deg_rna_df) > 0) {
  df <- deg_rna_df %>%
    mutate(
      logFC_capped   = pmax(pmin(logFC,  max_logFC), -max_logFC),
      negLogFDR_cap  = pmin(negLogFDR, max_negLogFDR)
    )

  n_up   <- sum(df$Sig == "Up")
  n_down <- sum(df$Sig == "Down")

  top_genes <- df %>%
    filter(Sig != "NS") %>%
    arrange(FDR) %>%
    group_by(Sig) %>%
    slice_head(n = 10) %>%
    ungroup()

  p_vol <- ggplot(df, aes(x = logFC_capped, y = negLogFDR_cap)) +
    geom_point(aes(color = Sig), alpha = 0.7, size = 1.2) +
    scale_color_manual(values = c("Up" = "#B2182B",
                                  "Down" = "#2166AC",
                                  "NS" = "gray")) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut),
               linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(fdr_cut),
               linetype = "dashed", color = "black") +
    scale_x_continuous(limits = c(-max_logFC, max_logFC)) +
    scale_y_continuous(limits = c(0, max_negLogFDR)) +
    geom_text_repel(
      data = top_genes,
      aes(label = Gene),
      size = 3, max.overlaps = 100
    ) +
    annotate("text", x =  max_logFC * 0.9, y = max_negLogFDR,
             label = paste0("Up: ", n_up),
             color = "#B2182B", size = 4, hjust = 1) +
    annotate("text", x = -max_logFC * 0.9, y = max_negLogFDR,
             label = paste0("Down: ", n_down),
             color = "#2166AC", size = 4, hjust = 0) +
    theme_classic() +
    labs(
      title = paste0("totalRNA Volcano: MLG3 vs (MLG1+MLG2)\n",
                     "(", nrow(df), " genes; raw≥1 in ≥",
                     prop_min*100, "% cells)"),
      x = "log2 Fold Change (MLG3 vs MLG1+MLG2)",
      y = "-log10(FDR)",
      color = "Significance"
    )

  out_vol <- file.path(out_dir, "Volcano_totalRNA_MLG3_vs_MLG1_2.pdf")
  ggsave(out_vol, p_vol, width = 7, height = 6)
  message("Volcano saved: ", out_vol)
}

genes_up <- deg_rna_df %>%
  filter(Sig == "Up") %>%
  pull(Gene) %>%
  unique()

message("Up genes (logFC>", lfc_cut, " & FDR<", fdr_cut, "): ", length(genes_up))

genes_use <- intersect(genes_up, rownames(totalRNA_norm_mlg))
length(genes_use)

ct_levels <- mlg_cts
n_ct      <- length(ct_levels)

totalRNA_norm_byCT <- matrix(
  NA_real_, nrow = length(genes_use), ncol = n_ct,
  dimnames = list(genes_use, ct_levels)
)
totalRNA_sum_byCT  <- totalRNA_norm_byCT
rbRNA_sum_byCT     <- totalRNA_norm_byCT

for (ct in ct_levels) {
  cells_ct <- cells_mlg[ct_vec == ct]
  if (length(cells_ct) == 0) next

  totalRNA_norm_byCT[, ct] <- Matrix::rowMeans(
    totalRNA_norm_mlg[genes_use, cells_ct, drop = FALSE]
  )
  totalRNA_sum_byCT[, ct]  <- Matrix::rowSums(
    totalRNA_counts_mlg[genes_use, cells_ct, drop = FALSE]
  )
  rbRNA_sum_byCT[, ct]     <- Matrix::rowSums(
    rbRNA_counts_mlg[genes_use, cells_ct, drop = FALSE]
  )
}

TE_byCT <- rbRNA_sum_byCT / totalRNA_sum_byCT
TE_byCT[!is.finite(TE_byCT)] <- NA_real_

valid_genes <- (rowSums(is.na(totalRNA_norm_byCT)) == 0) &
  (rowSums(is.na(TE_byCT))            == 0)

totalRNA_norm_byCT <- totalRNA_norm_byCT[valid_genes, , drop = FALSE]
TE_byCT            <- TE_byCT[valid_genes,            , drop = FALSE]

message("Up genes kept after removing NA rows: ", nrow(totalRNA_norm_byCT))

scale_rows <- function(mat) {
  m <- rowMeans(mat, na.rm = TRUE)
  s <- matrixStats::rowSds(mat, na.rm = TRUE)
  s[s == 0 | is.na(s)] <- 1
  (mat - m) / s
}

totalRNA_z <- scale_rows(totalRNA_norm_byCT)
TE_z       <- scale_rows(TE_byCT)

clust_mat <- cbind(totalRNA_z, TE_z)
colnames(clust_mat) <- c(
  paste0("RNA_", colnames(totalRNA_z)),
  paste0("TE_",  colnames(TE_z))
)

gene_dist   <- dist(clust_mat)
gene_hclust <- hclust(gene_dist, method = "ward.D2")
gene_clusters <- cutree(gene_hclust, k = k_clust)
row_split    <- factor(gene_clusters, levels = 1:k_clust)

gene_order       <- rownames(clust_mat)[gene_hclust$order]
totalRNA_z_ord   <- totalRNA_z[gene_order, , drop = FALSE]
TE_z_ord         <- TE_z[gene_order,       , drop = FALSE]
row_split_ord    <- row_split[gene_order]

zlim <- c(-1, 0, 1)

col_fun_total <- colorRamp2(
  zlim,
  c("#2166ac", "#ffffff", "#b2182b")
)

col_fun_te <- colorRamp2(
  zlim,
  c("#2166ac", "#ffffff", "#b2182b")
)

ht_total <- Heatmap(
  matrix           = totalRNA_z_ord,
  name             = "totalRNA_Z",
  col              = col_fun_total,
  show_row_names   = FALSE,
  cluster_rows     = FALSE,
  cluster_columns  = FALSE,
  column_names_rot = 45,
  column_title     = paste0("Up genes (MLG3 vs MLG1+2)\nMLG totalRNA (Z, k=", k_clust, ")"),
  column_title_side = "top",
  row_split        = row_split_ord,
  row_gap          = unit(1.5, "mm"),
  column_gap       = unit(4, "mm"),
  border           = TRUE
)

ht_te <- Heatmap(
  matrix           = TE_z_ord,
  name             = "TE_Z",
  col              = col_fun_te,
  show_row_names   = FALSE,
  cluster_rows     = FALSE,
  cluster_columns  = FALSE,
  column_names_rot = 45,
  column_title     = paste0("Up genes (MLG3 vs MLG1+2)\nMLG TE (Z, k=", k_clust, ")"),
  column_title_side = "top",
  row_split        = row_split_ord,
  row_gap          = unit(1.5, "mm"),
  column_gap       = unit(4, "mm"),
  border           = TRUE
)

ht_list <- ht_total + ht_te

out_ht_pdf <- file.path(out_dir,
                        paste0("MLG_UpGenes_totalRNA_TE_ComplexHeatmap_k", k_clust, ".pdf"))
pdf(out_ht_pdf, width = 6, height = 10)
draw(ht_list, heatmap_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_ht_pdf)

cluster_df <- data.frame(
  gene    = gene_order,
  cluster = as.integer(row_split_ord)
)
out_cluster_csv <- file.path(out_dir,
                             paste0("MLG_UpGenes_gene_clusters_k", k_clust, ".csv"))
write.csv(cluster_df, out_cluster_csv, row.names = FALSE)
message("Cluster table saved: ", out_cluster_csv)
saveRDS(list(rna=totalRNA_norm_byCT,te=TE_byCT,rna_z=totalRNA_z,te_z=TE_z,
 hc=gene_hclust,cluster=gene_clusters,order=gene_order),"heatmap_data.rds",compress=FALSE)
write.csv(data.frame(Gene=gene_order,Cluster=gene_clusters[gene_order],
 setNames(as.data.frame(totalRNA_z_ord), paste0("RNA_", colnames(totalRNA_z_ord))),
 setNames(as.data.frame(TE_z_ord), paste0("TE_", colnames(TE_z_ord)))),"heatmap_matrix.csv",row.names=FALSE)
write.csv(totalRNA_norm_byCT,"RNA_means.csv")
write.csv(TE_byCT,"TE_ratio_of_sums.csv")

type_levels <- c("4mWT", "8mWT", "14mWT", "4mAD", "8mAD", "14mAD")
replicate_levels <- c("replicate0", "replicate1")

make_type_matrices <- function(replicate_use) {
  cells_use <- cells_mlg
  if (replicate_use != "combined") {
    cells_use <- cells_use[meta[cells_use, "replicate"] == replicate_use]
  }
  rna <- te <- matrix(NA_real_, nrow = length(gene_order), ncol = length(type_levels),
                      dimnames = list(gene_order, type_levels))
  cell_counts <- integer(length(type_levels))
  names(cell_counts) <- type_levels
  for (tp in type_levels) {
    cells_tp <- cells_use[meta[cells_use, "type"] == tp]
    cell_counts[tp] <- length(cells_tp)
    if (!length(cells_tp)) next
    rna[, tp] <- Matrix::rowMeans(totalRNA_norm_all[gene_order, cells_tp, drop = FALSE])
    te[, tp] <- Matrix::rowSums(rbRNA_counts_all[gene_order, cells_tp, drop = FALSE]) /
      Matrix::rowSums(totalRNA_counts_all[gene_order, cells_tp, drop = FALSE])
  }
  list(rna = rna, te = te, cell_counts = cell_counts)
}

make_type_heatmap <- function(rna_z, te_z, title) {
  Heatmap(rna_z, name = "totalRNA_Z", col = col_fun_total,
          cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = TRUE,
          row_names_side = "left", row_names_gp = gpar(fontsize = 6),
          column_names_rot = 45, border = TRUE,
          column_title = paste0(title, " totalRNA by type")) +
    Heatmap(te_z, name = "TE_Z", col = col_fun_te,
            cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE,
            column_names_rot = 45, border = TRUE,
            column_title = paste0(title, " TE by type"))
}

for (rep_use in c("combined", replicate_levels)) {
  rep_dir <- if (rep_use == "combined") out_dir else file.path(out_dir, "by_replicate", rep_use)
  dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
  mat <- make_type_matrices(rep_use)
  write.csv(data.frame(type = names(mat$cell_counts), n_cells = unname(mat$cell_counts)),
            file.path(rep_dir, "byType_cell_counts.csv"), row.names = FALSE)
  for (cl in seq_len(k_clust)) {
    genes_cl <- gene_order[gene_clusters[gene_order] == cl]
    if (rep_use == "combined") {
      write.csv(data.frame(Gene = genes_cl), file.path(out_dir, paste0("Cluster", cl, "_genes_k3.csv")), row.names = FALSE)
    }
    valid <- rowSums(!is.finite(mat$rna[genes_cl, , drop = FALSE])) == 0 &
      rowSums(!is.finite(mat$te[genes_cl, , drop = FALSE])) == 0
    writeLines(genes_cl[!valid], file.path(rep_dir, paste0("Cluster", cl, "_excluded_byType_nonfinite_genes.txt")))

    genes_plot <- genes_cl[valid]

    rr <- scale_rows(mat$rna[genes_plot, , drop = FALSE])
    tt <- scale_rows(mat$te[genes_plot, , drop = FALSE])
    title <- paste0("Cluster", cl, if (rep_use == "combined") "" else paste0(" ", rep_use))
    ht <- make_type_heatmap(rr, tt, title)
    stem <- paste0("Cluster", cl, "_totalRNA_TE_byType")
    pdf(file.path(rep_dir, paste0(stem, ".pdf")), width = 8, height = 10)
    draw(ht, heatmap_legend_side = "right")
    dev.off()
    png(file.path(rep_dir, paste0(stem, ".png")), width = 1600, height = 2000, res = 200)
    draw(ht, heatmap_legend_side = "right")
    dev.off()

    write.csv(data.frame(Gene = genes_plot,
                         setNames(as.data.frame(rr), paste0("RNA_", colnames(rr))),
                         setNames(as.data.frame(tt), paste0("TE_", colnames(tt)))),
              file.path(rep_dir, paste0("Cluster", cl, "_byType_heatmap_matrix.csv")), row.names = FALSE)
    write.csv(mat$rna[genes_cl, , drop = FALSE], file.path(rep_dir, paste0("Cluster", cl, "_RNA_means_byType.csv")))
    write.csv(mat$te[genes_cl, , drop = FALSE], file.path(rep_dir, paste0("Cluster", cl, "_TE_ratio_of_sums_byType.csv")))
  }
}

perform_go_analysis <- function(genes, ont, universe = NULL) {
  if (is.null(universe)) {
    enrichGO(
      gene          = genes,
      OrgDb         = org.Mm.eg.db,
      keyType       = "SYMBOL",
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05
    )
  } else {
    enrichGO(
      gene          = genes,
      OrgDb         = org.Mm.eg.db,
      keyType       = "SYMBOL",
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      universe      = universe
    )
  }
}

process_go_data <- function(go_data, category) {
  if (is.null(go_data)) return(NULL)
  go_df_raw <- as.data.frame(go_data)
  if (nrow(go_df_raw) == 0) return(NULL)

  go_df <- go_df_raw %>%
    tidyr::separate(GeneRatio,
                    into = c("GeneInTerm", "GeneInBackground"),
                    sep  = "/") %>%
    mutate(
      GeneRatio = as.numeric(GeneInTerm) / as.numeric(GeneInBackground),
      pval_log  = -log10(p.adjust),
      Category  = category
    ) %>%
    arrange(p.adjust) %>%
    slice_head(n = 5)
  go_df
}

create_combined_plot <- function(go_bp, go_mf, go_cc, title) {
  go_bp_clean <- process_go_data(go_bp, "Biological Process")
  go_mf_clean <- process_go_data(go_mf, "Molecular Function")
  go_cc_clean <- process_go_data(go_cc, "Cellular Component")

  go_combined <- bind_rows(go_bp_clean, go_mf_clean, go_cc_clean) %>% na.omit()
  if (nrow(go_combined) == 0) return(NULL)

  category_order <- c("Biological Process", "Molecular Function", "Cellular Component")
  go_combined$Category <- factor(go_combined$Category, levels = category_order)

  go_sorted <- bind_rows(lapply(category_order, function(cat) {
    go_combined %>%
      filter(Category == cat) %>%
      arrange(desc(pval_log))
  }))

  go_sorted$Description <- factor(go_sorted$Description, levels = rev(go_sorted$Description))
  scale_factor <- max(go_sorted$pval_log) / max(go_sorted$GeneRatio)

  category_colors_bar    <- c("Biological Process" = "#9FD4EC",
                              "Molecular Function" = "#FFDFAD",
                              "Cellular Component" = "#D0BCDF")
  category_colors_points <- c("Biological Process" = "#0F89CA",
                              "Molecular Function" = "#FCA828",
                              "Cellular Component" = "#74509C")

  p <- ggplot(go_sorted, aes(y = Description)) +
    geom_bar(aes(x = pval_log, fill = Category),
             stat = "identity", alpha = 0.6) +
    scale_fill_manual(values = category_colors_bar) +
    geom_path(aes(x = GeneRatio * scale_factor, group = Category),
              color = "black", size = 0.75) +
    geom_point(aes(x = GeneRatio * scale_factor, color = Category),
               size = 3) +
    scale_color_manual(values = category_colors_points) +
    scale_x_continuous(
      name = "-log10(adjusted p-value)",
      sec.axis = sec_axis(~ . / scale_factor, name = "Gene Ratio")
    ) +
    labs(y = "", title = title) +
    theme_minimal() +
    theme(
      panel.border   = element_rect(colour = "black", fill = NA),
      axis.text      = element_text(color = "black", size = 12),
      axis.title     = element_text(size = 12),
      legend.position = "right",
      legend.text    = element_text(size = 12),
      legend.title   = element_text(size = 12)
    )
  p
}

go_results <- list()
for (ont in c("BP", "MF", "CC")) {
  for (cl in seq_len(k_clust)) {
    genes_cl <- gene_order[gene_clusters[gene_order] == cl]
    for (bg in c("noBG", "withBG")) {
      go_dir <- file.path(out_dir, paste0("GO_", bg, "_k3"))
      dir.create(go_dir, showWarnings = FALSE)
      key <- paste(cl, bg, ont, sep = "/")
      if (length(genes_cl) < 5) {
        go_results[[key]] <- data.frame()
        writeLines("Fewer than 5 genes: skipped under V05 rule.",
                   file.path(go_dir, paste0("Cluster", cl, "_", ont, "_SKIPPED.txt")))
        next
      }
      go <- perform_go_analysis(genes_cl, ont,
                                universe = if (bg == "noBG") NULL else rownames(totalRNA_z))
      all_tested <- if (is.null(go)) data.frame() else go@result
      significant <- if (is.null(go)) data.frame() else as.data.frame(go)
      write.csv(all_tested, file.path(go_dir, paste0("Cluster", cl, "_", ont, "_ALL_tested.csv")), row.names = FALSE)
      write.csv(significant, file.path(go_dir, paste0("Cluster", cl, "_", ont, "_significant.csv")), row.names = FALSE)
      saveRDS(go, file.path(go_dir, paste0("Cluster", cl, "_", ont, "_enrichGO.rds")))
      go_results[[key]] <- significant
    }
  }
}
for (cl in seq_len(k_clust)) {
  for (bg in c("noBG", "withBG")) {
    gb <- go_results[[paste(cl, bg, "BP", sep = "/")]]
    gm <- go_results[[paste(cl, bg, "MF", sep = "/")]]
    gcc <- go_results[[paste(cl, bg, "CC", sep = "/")]]
    go_dir <- file.path(out_dir, paste0("GO_", bg, "_k3"))
    top <- bind_rows(process_go_data(gb, "BP"), process_go_data(gm, "MF"), process_go_data(gcc, "CC"))
    write.csv(top, file.path(go_dir, paste0("Cluster", cl, "_TopTerms.csv")), row.names = FALSE)
    p <- create_combined_plot(gb, gm, gcc, paste0("GO (", bg, ") - k=3, Cluster ", cl))
    fn <- file.path(go_dir, paste0("GO_", bg, "_k3_Cluster", cl, ".pdf"))
    if (!is.null(p)) {
      ggsave(fn, p, width = 12, height = 6)
    } else {
      pdf(fn, width = 10, height = 4)
      plot.new()
      text(0.5, 0.6, paste0("K3 Cluster ", cl))
      text(0.5, 0.4, "No significant GO terms under the V05 rules.")
      dev.off()
    }
  }
}
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
writeLines("DONE: pooled V05 DEG, K3 heatmap/GO and fixed-module by-replicate type heatmaps.",
           file.path(out_dir, "completed.txt"))
