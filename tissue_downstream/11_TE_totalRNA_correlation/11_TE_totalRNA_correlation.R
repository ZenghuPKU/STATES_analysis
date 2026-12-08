library(Matrix)
library(dplyr)
library(Seurat)
library(ggplot2)
library(ggrepel)
library(readr)
library(tidyr)
rm(list = ls())
project_dir <- Sys.getenv("WNN_PROJECT_DIR", "")
if (!nzchar(project_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)

  project_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
project_dir <- normalizePath(project_dir)
input_rds <- file.path(project_dir, "../states_WT_WNN_celltypes_identification.rds")
output_dir <- file.path(project_dir, "../11_TE_totalRNA_correlation/results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

point_col <- "#2166AC"

states <- readRDS(input_rds)

totalRNA_raw_mat <- Seurat::GetAssayData(states, assay = "totalRNA", slot = "counts")
rbRNA_raw_mat    <- Seurat::GetAssayData(states, assay = "rbRNA", slot = "counts")
meta_ad          <- states@meta.data

s_total <- CreateSeuratObject(counts = totalRNA_raw_mat, meta.data = meta_ad)
s_ribo  <- CreateSeuratObject(counts = rbRNA_raw_mat,    meta.data = meta_ad)

norm_total_mat <- as.matrix(GetAssayData(states, assay = "totalRNA", slot = "data"))

keep_cells <- Reduce(intersect, list(colnames(s_total), colnames(s_ribo),
                                     colnames(norm_total_mat), rownames(states@meta.data)))

total_raw <- as.matrix(GetAssayData(s_total, slot = "counts"))[, keep_cells, drop = FALSE]
ribo_raw  <- as.matrix(GetAssayData(s_ribo,  slot = "counts"))[, keep_cells, drop = FALSE]
norm_tot  <- norm_total_mat[, keep_cells, drop = FALSE]
meta_df   <- states@meta.data[keep_cells, , drop = FALSE]

common_genes <- Reduce(intersect, list(rownames(total_raw), rownames(ribo_raw), rownames(norm_tot)))

total_raw <- total_raw[common_genes, , drop = FALSE]
ribo_raw  <- ribo_raw[common_genes,  , drop = FALSE]
norm_tot  <- norm_tot[common_genes,  , drop = FALSE]

source(file.path(project_dir, "00_Analysis_config.R"))
label3celltype_colors <- colors_l3
label2celltype_colors <- colors_l2

order_l3 <- setdiff(order_l3, "Mix")
order_l2 <- setdiff(order_l2, "Mix")

markers_l3 <- c("Myh11", "Myl9", "Ptgds", "Gjb2", "Rgs5", "Ly6c1", "Vim", "Rarres2", "Ttr", "Enpp2",
  "Hexb", "C1qa", "Slc6a11", "Sparc", "Clu", "Gstm1", "Apoe", "Slc1a2", "Mertk", "Mfge8",
  "Pdgfra", "Cacng4", "Mbp", "Mobp", "Mag", "Mog", "Gng8", "Cadps2", "Prkcd", "Ntng1",
  "Cnr1", "Vip", "Sst", "Pvalb", "Gad2", "Gad1", "Ppp1r1b", "Adora2a", "C1ql2", "Rprm",
  "Sncb", "Cplx1", "Map1a", "Map2", "Rgs4", "Lamp5", "Cux2", "Chgb", "Rgs14", "Wfs1",
  "Ppp3r1")
markers_l2 <- c("Flt1", "Ly6c1", "Ly6e", "Ptgds", "Rgs5", "Rarres2", "Clic6", "Folr1", "Enpp2", "Ttr",
  "Ctss", "C1qc", "Csf1r", "C1qa", "Hexb", "Clu", "Mt2", "Atp1b2", "Gja1", "Aldoc",
  "Cacng4", "Olig2", "Sox10", "Pdgfra", "Ptprz1", "Trf", "Cnp", "Fth1", "Mobp", "Plp1",
  "Resp18", "Hap1", "Cadps2", "Gng8", "Tac2", "Tubb5", "Ntng1", "Prkcd", "Sparc", "Sparcl1",
  "Npy", "Sst", "Pvalb", "Gad2", "Gad1", "Hpca", "Nell2", "Mapk1", "Ppp3r1", "Nrgn")

build_long_norel <- function(label_col, genes_keep = NULL,
                             exclude_levels = c("Mix"), min_cells_per_ct = 1) {
  labs <- as.character(meta_df[[label_col]])
  names(labs) <- colnames(norm_tot)

  ct_tab <- sort(table(labs), decreasing = TRUE)
  ct_use <- setdiff(names(ct_tab), exclude_levels)
  ct_use <- ct_use[ct_tab[ct_use] >= min_cells_per_ct]

  genes <- if (is.null(genes_keep)) rownames(norm_tot) else intersect(genes_keep, rownames(norm_tot))

  out <- lapply(ct_use, function(ct) {
    cells <- names(labs)[labs == ct]
    if (!length(cells)) return(NULL)

    mean_norm_ct <- rowMeans(norm_tot[genes, cells, drop = FALSE], na.rm = TRUE)

    sum_tot_ct <- rowSums(total_raw[genes, cells, drop = FALSE], na.rm = TRUE)
    sum_rib_ct <- rowSums(ribo_raw[genes,  cells, drop = FALSE], na.rm = TRUE)
    TE_ct      <- sum_rib_ct / sum_tot_ct
    TE_ct[!is.finite(TE_ct)] <- NA_real_

    data.frame(
      Gene = genes,
      CellType = ct,
      mean_norm_totalRNA = as.numeric(mean_norm_ct),
      TE_raw = as.numeric(TE_ct),
      stringsAsFactors = FALSE
    )
  })

  L <- dplyr::bind_rows(out)
  L <- L %>% dplyr::filter(is.finite(mean_norm_totalRNA), is.finite(TE_raw))
  L
}

per_gene_corr_linear <- function(L) {
  if (!nrow(L)) {
    return(data.frame(Gene = character(0), N_Celltypes = integer(0),
                      Pearson_r = numeric(0), stringsAsFactors = FALSE))
  }
  genes <- unique(L$Gene)
  res <- lapply(genes, function(g) {
    df <- L[L$Gene == g, , drop = FALSE]
    x <- df$mean_norm_totalRNA
    y <- df$TE_raw
    ok <- is.finite(x) & is.finite(y)
    n_ok <- sum(ok)
    r <- if (n_ok >= 3) suppressWarnings(suppressMessages(cor(x[ok], y[ok], method = "pearson"))) else NA_real_
    data.frame(Gene = g, Pearson_r = r, stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

plot_marker_scatter_linear <- function(L, label_tag, order_vec, color_vec,
                                       point_size = 2.2, label_size = 2.6,
                                       min_ct_points = 3) {
  out_dir <- file.path(paste0("out_", label_tag)); if (!dir.exists(out_dir)) dir.create(out_dir, FALSE)
  L$CellType <- factor(L$CellType, levels = intersect(order_vec, unique(L$CellType)))
  colors_use <- color_vec[levels(L$CellType)]

  pdf_file <- file.path(out_dir, paste0(label_tag, "_MARKERS_scatter_totalRNA_vs_TE_BY_GENE.pdf"))
  pdf(pdf_file, width = 6.8, height = 6.2)
  for (g in unique(L$Gene)) {
    df <- L %>% dplyr::filter(Gene == g) %>% dplyr::filter(is.finite(mean_norm_totalRNA), is.finite(TE_raw))
    r_val <- NA_real_
    if (nrow(df) >= min_ct_points) {
      r_val <- suppressWarnings(cor(df$mean_norm_totalRNA, df$TE_raw, method = "pearson"))
    }
    p <- ggplot(df, aes(x = mean_norm_totalRNA, y = TE_raw, color = CellType, label = CellType)) +
      geom_point(size = point_size, alpha = 0.9) +
      geom_smooth(method = "lm", se = TRUE, color = "grey30", linewidth = 0.8) +
      ggrepel::geom_text_repel(size = label_size, max.overlaps = Inf, segment.alpha = 0.5) +
      scale_color_manual(values = colors_use, drop = FALSE) +
      labs(
        title = paste0(label_tag, " | ", g, "  (per gene across cell types)"),
        subtitle = paste0("Pearson r = ", ifelse(is.finite(r_val), sprintf('%.3f', r_val), "NA"),
                          " | n CT = ", nrow(df)),
        x = "totalRNA",
        y = "TE"
      ) +
      theme_minimal(base_size = 12) + theme(legend.position = "none")
    print(p)
  }
  dev.off()
  message("Saved marker scatters: ", pdf_file)
}

plot_marker_r_density <- function(per_gene_df, label_tag, markers_vec, fill = "#3182BD") {
  out_dir <- file.path(paste0("out_", label_tag)); if (!dir.exists(out_dir)) dir.create(out_dir, FALSE)
  df <- per_gene_df %>% dplyr::filter(is.finite(Pearson_r), Gene %in% markers_vec)
  if (!nrow(df)) { message("No markers with finite r for ", label_tag); return(invisible(NULL)) }
  df <- df %>% dplyr::arrange(Pearson_r)
  readr::write_csv(df, file.path(out_dir, paste0(label_tag, "_MARKERS_per_gene_correlation.csv")))
  med_r <- median(df$Pearson_r)
  p <- ggplot(df, aes(x = Pearson_r)) +
    geom_density(fill = fill, alpha = 0.35, color = fill, linewidth = 1) +
    geom_rug(aes(x = Pearson_r), sides = "b", color = fill, alpha = 0.85, size = 0.55) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = med_r, linetype = "solid") +
    labs(
      title = paste0(label_tag, " | Marker r density"),
      subtitle = paste0("n markers = ", nrow(df), "  |  median r = ", sprintf('%.3f', med_r)),
      x = "Pearson r",
      y = "Density"
    ) + theme_minimal(base_size = 12)
  ggsave(filename = file.path(out_dir, paste0(label_tag, "_MARKERS_r_density.pdf")),
         plot = p, width = 6.8, height = 4.8, dpi = 300)
  ggsave(filename = file.path(out_dir, paste0(label_tag, "_MARKERS_r_density.png")),
         plot = p, width = 6.8, height = 4.8, dpi = 300)
}

plot_allgenes_r_density <- function(per_gene_df, label_tag, fill = "#2166AC", add_rug = FALSE, rug_max_n = 1000) {
  out_dir <- file.path(paste0("out_", label_tag)); if (!dir.exists(out_dir)) dir.create(out_dir, FALSE)
  df <- per_gene_df[is.finite(per_gene_df$Pearson_r), , drop = FALSE]
  if (!nrow(df)) { message("No finite r for all genes under ", label_tag); return(invisible(NULL)) }
  n        <- nrow(df)
  median_r <- median(df$Pearson_r)
  q25      <- as.numeric(quantile(df$Pearson_r, 0.25, names = FALSE))
  q75      <- as.numeric(quantile(df$Pearson_r, 0.75, names = FALSE))
  readr::write_csv(df, file.path(out_dir, paste0(label_tag, "_DETECTEDGENES_per_gene_correlation.csv")))
  p <- ggplot(df, aes(x = Pearson_r)) +
    geom_density(fill = fill, alpha = 0.30, color = fill, linewidth = 1) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = median_r, linetype = "solid") +
    labs(
      title = paste0(label_tag, " | Detected genes r density"),
      subtitle = paste0("n = ", n, "  |  median r = ", sprintf('%.3f', median_r),
                        "  |  IQR [", sprintf('%.3f', q25), ", ", sprintf('%.3f', q75), "]"),
      x = "Pearson r",
      y = "Density"
    ) + theme_minimal(base_size = 12)
  if (isTRUE(add_rug)) {
    set.seed(1L)
    idx <- if (nrow(df) > rug_max_n) sample.int(nrow(df), rug_max_n) else seq_len(nrow(df))
    p <- p + geom_rug(data = df[idx, , drop = FALSE], aes(x = Pearson_r), sides = "b",
                      color = fill, alpha = 0.5, size = 0.4)
  }
  ggsave(filename = file.path(out_dir, paste0(label_tag, "_DETECTEDGENES_r_density.pdf")),
         plot = p, width = 6.8, height = 4.8, dpi = 300)
  ggsave(filename = file.path(out_dir, paste0(label_tag, "_DETECTEDGENES_r_density.png")),
         plot = p, width = 6.8, height = 4.8, dpi = 300)
}

run_norel_pipeline <- function(label_col, label_tag, order_vec, color_vec, markers_vec,
                               exclude_levels = c("Mix")) {
  message("== Running NOREL pipeline: ", label_tag, " ==")
  L_all <- build_long_norel(label_col, genes_keep = NULL, exclude_levels = exclude_levels)
  per_gene_all <- per_gene_corr_linear(L_all)
  plot_allgenes_r_density(per_gene_all, label_tag, fill = "#2166AC", add_rug = FALSE)
  mk <- intersect(markers_vec, unique(L_all$Gene))
  if (length(mk)) {
    L_mk <- L_all %>% dplyr::filter(Gene %in% mk)
    if (label_tag == "label2") L_mk <- L_mk[order(match(L_mk$Gene, mk)), , drop = FALSE]
    per_gene_mk <- per_gene_all %>% dplyr::filter(Gene %in% mk)
    plot_marker_scatter_linear(L_mk, label_tag, order_vec, color_vec)
    plot_marker_r_density(per_gene_mk, label_tag, mk, fill = "#3182BD")
  } else {
    message("No markers found in dataset for ", label_tag)
  }
  invisible(list(L_all = L_all, per_gene_all = per_gene_all))
}

run_norel_pipeline("states_wnn_alg1_label2", "label2", order_l2, label2celltype_colors, markers_l2)
run_norel_pipeline("states_wnn_alg1_label3", "label3", order_l3, label3celltype_colors, markers_l3)
