rm(list = ls())
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(destiny)
  library(SingleCellExperiment)
  library(slingshot)
  library(viridis)
  library(fields)
})

code_dir <- Sys.getenv("WNN_CODE_DIR", "")
if (!nzchar(code_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
source(file.path(code_dir, "00_Runtime.R"))
input_rds <- public_rds
output_dir <- file.path(code_dir, "../08_MLG_slingshot/results/02_Harmony")
curve_dir <- file.path(output_dir, "Pseudotime_Trajectories_dualAxis_smooth")

dir.create(curve_dir, recursive = TRUE, showWarnings = FALSE)

RhpcBLASctl::blas_set_num_threads(2L)
RhpcBLASctl::omp_set_num_threads(2L)
params <- list(
  seed = 42, n_hvg = 1500, n_pcs = 50, harmony_theta = 2,
  n_harmony_dims = 25, start_cluster = "MLG1", end_cluster = "MLG3",
  max_iterations = 15, convergence_threshold = 0.001,
  n_bins = 25, min_cells_bin = 20, spline_spar = 0.5
)
set.seed(params$seed)
genes_to_plot <- c("Trem2", "Cd9")
mlg_lineage <- c("MLG1", "MLG2", "MLG3")

states <- readRDS(input_rds)
DefaultAssay(states) <- "totalRNA"

mlg_cells <- rownames(states@meta.data)[states$states_nn_alg1_label3 %in% mlg_lineage]
mlg_subset <- subset(states, cells = mlg_cells)
mlg_subset$MLG_subtype <- mlg_subset$states_nn_alg1_label3
Idents(mlg_subset) <- factor(mlg_subset$MLG_subtype, levels = mlg_lineage)

message("Recomputing Harmony for ", ncol(mlg_subset), " MLG cells")
mlg_subset <- NormalizeData(mlg_subset, verbose = FALSE)
mlg_subset <- FindVariableFeatures(mlg_subset, selection.method = "vst",
                                  nfeatures = params$n_hvg, verbose = FALSE)
mlg_subset <- ScaleData(mlg_subset, features = VariableFeatures(mlg_subset), verbose = FALSE)
mlg_subset <- RunPCA(mlg_subset, features = VariableFeatures(mlg_subset),
                     npcs = params$n_pcs, verbose = FALSE)
mlg_subset <- harmony::RunHarmony(
  mlg_subset, group.by.vars = "replicate", reduction.use = "pca",
  dims.use = seq_len(params$n_pcs), reduction.save = "harmony.trajectory",
  project.dim = FALSE, theta = params$harmony_theta, verbose = TRUE
)

pca_embeddings <- Embeddings(mlg_subset, reduction = "harmony.trajectory")
pca_for_dm <- pca_embeddings[, seq_len(params$n_harmony_dims), drop = FALSE]
dup_flag <- duplicated(pca_for_dm)
pca_for_dm_unique <- pca_for_dm[!dup_flag, , drop = FALSE]
message("Fitting DiffusionMap; duplicate rows excluded: ", sum(dup_flag))
dm <- DiffusionMap(pca_for_dm_unique, sigma = "local", distance = "euclidean")
dm_embeddings <- as.data.frame(eigenvectors(dm))
colnames(dm_embeddings) <- paste0("DC", seq_len(ncol(dm_embeddings)))
rownames(dm_embeddings) <- rownames(pca_for_dm_unique)

sce <- SingleCellExperiment(colData = S4Vectors::DataFrame(mlg_subset@meta.data))
colnames(sce) <- colnames(mlg_subset)
sce$cluster <- Idents(mlg_subset)
dm_mat <- as.matrix(dm_embeddings[, 1:2])
common_cells <- intersect(rownames(dm_mat), colnames(sce))
sce <- sce[, common_cells]
dm_mat <- dm_mat[common_cells, , drop = FALSE]
reducedDim(sce, "Diffusion") <- dm_mat
diffusion_coords <- reducedDim(sce, "Diffusion")
xlim_all <- range(diffusion_coords[, 1])
ylim_all <- range(diffusion_coords[, 2])

message("Fitting Slingshot")
sce <- slingshot(
  sce, clusterLabels = "cluster", reducedDim = "Diffusion",
  start.clus = params$start_cluster, end.clus = params$end_cluster,
  extend = "n", stretch = 0, maxit = params$max_iterations,
  thresh = params$convergence_threshold
)
pt_mat <- slingPseudotime(sce)
paths <- slingLineages(sce)
target <- which(vapply(paths, function(z) tail(z, 1) == params$end_cluster, logical(1)))

selected_lineage <- target[which.max(vapply(paths[target], length, integer(1)))]

pseudotime_lineage1 <- pt_mat[, selected_lineage]
pt_min <- min(pseudotime_lineage1, na.rm = TRUE)
pt_max <- max(pseudotime_lineage1, na.rm = TRUE)

pseudotime_scaled <- (pseudotime_lineage1 - pt_min) / (pt_max - pt_min)
names(pseudotime_scaled) <- rownames(pt_mat)

cols_clu <- c(MLG1 = "#A9B4D8", MLG2 = "darkgreen", MLG3 = "darkorange")
pal_pt <- viridis(100, option = "plasma")
cols_pt <- pal_pt[cut(pseudotime_scaled, breaks = 100, labels = FALSE)]

save_diffusion_pdf <- function(filename, colors, title, legend_colors = NULL,
                               colorbar = FALSE, width = 8) {
  pdf(file.path(output_dir, filename), width = width, height = 8)
  on.exit(dev.off())
  par(mar = c(5, 4, 4, if (colorbar) 5 else 2) + 0.1)
  plot(diffusion_coords, col = colors, pch = 16, cex = 0.4, asp = 1,
       xlab = "Diffusion Component 1", ylab = "Diffusion Component 2",
       main = title, xlim = xlim_all, ylim = ylim_all)
  lines(SlingshotDataSet(sce), lwd = 2)
  if (!is.null(legend_colors)) {
    legend("topright", legend = names(legend_colors), col = legend_colors,
           pch = 16, cex = 0.6)
  }
  if (colorbar) {
    image.plot(legend.only = TRUE, zlim = c(0, 1), col = pal_pt,
               legend.lab = "Pseudotime (0-1)", legend.line = 2)
  }
}

save_diffusion_pdf("Diffusion_MLG_pseudotime.pdf", cols_pt,
                   "MLG lineage: Slingshot pseudotime", colorbar = TRUE, width = 8.5)
save_diffusion_pdf("MLG_DiffusionMap_QC_byCluster.pdf", cols_clu[as.character(sce$cluster)],
                   "MLG lineage: Diffusion Map (by cluster)", legend_colors = cols_clu)

pt_all <- pseudotime_scaled[colnames(sce)]
pt_valid <- pt_all[is.finite(pt_all)]
cells_valid <- names(pt_valid)
bin_id <- cut(pt_valid, breaks = params$n_bins, labels = FALSE, include.lowest = TRUE)
bin_pt_center <- tapply(pt_valid, bin_id, mean, na.rm = TRUE)
totalRNA_norm <- GetAssayData(mlg_subset, assay = "totalRNA", slot = "data")
totalRNA_counts <- GetAssayData(states, assay = "totalRNA", slot = "counts")
rbRNA_counts <- GetAssayData(states, assay = "rbRNA", slot = "counts")

trajectory_curves <- list()
for (gn in genes_to_plot) {
  bins <- lapply(sort(unique(bin_id)), function(b) {
    cells_b <- cells_valid[bin_id == b]
    if (length(cells_b) < params$min_cells_bin) return(NULL)
    total_mean <- mean(as.numeric(totalRNA_norm[gn, cells_b]), na.rm = TRUE)
    total_sum <- sum(as.numeric(totalRNA_counts[gn, cells_b]), na.rm = TRUE)
    rb_sum <- sum(as.numeric(rbRNA_counts[gn, cells_b]), na.rm = TRUE)
    te <- if (is.finite(total_sum) && total_sum > 0) rb_sum / total_sum else NA_real_
    if (!is.finite(te) || te < 0) te <- NA_real_
    data.frame(PT_center = bin_pt_center[as.character(b)],
               totalRNA_mean = total_mean, TE_raw = te)
  })
  df_g <- bind_rows(bins) %>%
    filter(is.finite(totalRNA_mean), is.finite(TE_raw), is.finite(PT_center))

  fit_total <- smooth.spline(df_g$PT_center, df_g$totalRNA_mean, spar = params$spline_spar)
  fit_te <- smooth.spline(df_g$PT_center, df_g$TE_raw, spar = params$spline_spar)
  x_new <- seq(min(df_g$PT_center), max(df_g$PT_center), length.out = 400)
  df_plot <- data.frame(PT_center = x_new,
                        totalRNA_mean = predict(fit_total, x_new)$y,
                        TE_raw = predict(fit_te, x_new)$y)
  df_plot <- df_plot[is.finite(df_plot$totalRNA_mean) & is.finite(df_plot$TE_raw), ]

  total_min <- min(df_plot$totalRNA_mean)
  total_span <- max(df_plot$totalRNA_mean) - total_min
  te_min <- min(df_plot$TE_raw)
  te_span <- max(df_plot$TE_raw) - te_min

  df_plot$TE_scaled <- (df_plot$TE_raw - te_min) * (total_span / te_span) + total_min
  inv_trans <- local({
    rna_min <- total_min; rna_span <- total_span
    TE_min <- te_min; TE_span <- te_span
    function(y) (y - rna_min) * (TE_span / rna_span) + TE_min
  })

  p_traj <- ggplot(df_plot, aes(x = PT_center)) +
    geom_line(aes(y = totalRNA_mean, color = "totalRNA"), size = 0.7) +
    geom_line(aes(y = TE_scaled, color = "TE"), size = 0.7) +
    scale_y_continuous(
      name = "totalRNA (Seurat data slot, log-normalized, smoothed)",
      sec.axis = sec_axis(trans = inv_trans, name = "TE (sum rbRNA / sum totalRNA, smoothed)")
    ) +
    scale_color_manual(
      values = c(totalRNA = "#1f78b4", TE = "#e31a1c"),
      breaks = c("totalRNA", "TE"),
      labels = c("totalRNA (mean, smooth)", "TE (raw ratio, smooth)")
    ) +
    theme_classic() +
    theme(axis.title.y.right = element_text(color = "#e31a1c"),
          axis.title.y.left = element_text(color = "#1f78b4"),
          legend.title = element_blank()) +
    labs(title = paste0("Pseudotime trajectory of ", gn, " (MLG lineage)"),
         x = "Pseudotime (scaled 0-1, Slingshot lineage 1)")

  ggsave(file.path(curve_dir, paste0("Pseudotime_trajectory_", gn, "_dualAxis_smooth.pdf")),
         p_traj, width = 8, height = 4)
  trajectory_curves[[gn]] <- df_plot
}

message("Saved the four selected PDFs to: ", output_dir)
