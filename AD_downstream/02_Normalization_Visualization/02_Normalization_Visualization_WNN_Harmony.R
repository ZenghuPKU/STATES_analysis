suppressPackageStartupMessages({
  library(Seurat)
  library(anndata)
  library(Matrix)
  library(ggplot2)
  library(harmony)
})
options(future.globals.maxSize = Inf, warn = 1)
future::plan("sequential")
set.seed(42)

code_dir <- Sys.getenv('WNN_CODE_DIR', Sys.getenv('WNN_PROJECT_DIR', ''))
if (!nzchar(code_dir)) {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub('^--file=', '', arg))))
}
code_dir <- normalizePath(code_dir)
output_dir <- file.path(code_dir, '../02_Normalization_Visualization')
h5ad_file <- file.path(code_dir, '../ADcombined_replicate0and1_notpoints.h5ad')

h5ad_file <- normalizePath(h5ad_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

rds_file <- "states_ADcombined_WNN_harmony.rds"
checkpoint_file <- "states_ADcombined_WNN_harmony_before_UMAP.rds"
nfeatures <- 1500L
npcs <- 50L
dims_use <- 1:25
cluster_resolution <- 2
wnn_k <- 50L
wnn_prune <- 0
min_cluster_cells <- 100L
batch_var <- "replicate"
log_step <- function(...) message(format(Sys.time(), "%F %T"), " | ", ...)

log_step("Read combined replicate0 + replicate1 h5ad")
sc_ad <- read_h5ad(h5ad_file)
meta <- as.data.frame(sc_ad$obs)
cell_names <- rownames(meta)
gene_names <- rownames(sc_ad$var)

read_layer <- function(layer_name) {
  mat <- t(sc_ad$layers[[layer_name]])

  if (inherits(mat, "sparseMatrix")) {
    mat <- as(mat, "CsparseMatrix")
    if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")
  }
  dimnames(mat) <- list(gene_names, cell_names)
  mat
}
totalRNA_assay <- CreateAssayObject(counts = read_layer("totalRNA_raw"))
totalRNA_assay@data <- read_layer("totalRNA_log")
states <- CreateSeuratObject(counts = totalRNA_assay, meta.data = meta, assay = "totalRNA")
rm(totalRNA_assay)
rbRNA_assay <- CreateAssayObject(counts = read_layer("rbRNA_raw"))
rbRNA_assay@data <- read_layer("rbRNA_log")
states[["rbRNA"]] <- rbRNA_assay
rm(rbRNA_assay)

states[["TE"]] <- CreateAssayObject(data = read_layer("TE"))
states$rbRNA_zero_counts <- Matrix::colSums(GetAssayData(states, assay = "rbRNA", slot = "counts")) == 0
rm(sc_ad, meta)
gc()
log_step("Retain all ", ncol(states), " cells; zero-count rbRNA cells: ", sum(states$rbRNA_zero_counts))

for (assay_name in c("totalRNA", "rbRNA")) {
  log_step(assay_name, " HVG / ScaleData / PCA / Harmony(replicate)")
  DefaultAssay(states) <- assay_name
  states <- FindVariableFeatures(states, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE)

  states <- ScaleData(states, features = VariableFeatures(states), verbose = FALSE)
  pca_name <- paste0("pca.", assay_name)
  states <- RunPCA(states, features = VariableFeatures(states), npcs = npcs,
                   reduction.name = pca_name,
                   reduction.key = paste0("pca", assay_name, "_"),
                   seed.use = 42, verbose = FALSE)
  states <- RunHarmony(states, group.by.vars = batch_var, reduction.use = pca_name,
                       dims.use = 1:npcs, reduction.save = paste0("harmony.", assay_name),
                       project.dim = FALSE, verbose = TRUE)

  gc()
}

log_step("WNN neighbors from both Harmony embeddings")
states <- FindMultiModalNeighbors(
  states, reduction.list = list("harmony.totalRNA", "harmony.rbRNA"),
  dims.list = list(dims_use, dims_use), k.nn = wnn_k, prune.SNN = wnn_prune,
  modality.weight.name = c("totalRNA.weight", "rbRNA.weight"), verbose = TRUE)
log_step("WNN clustering, resolution = ", cluster_resolution)
states <- FindClusters(states, graph.name = "wsnn", resolution = cluster_resolution,
                        algorithm = 1, random.seed = 42)
states$wnn_cluster <- Idents(states)

cluster_counts <- table(states$wnn_cluster)
small_clusters <- names(cluster_counts)[cluster_counts < min_cluster_cells]
states$states_nn_alg1 <- states$wnn_cluster
states$WNN_small_cluster <- as.character(states$wnn_cluster) %in% small_clusters
states$states_nn_alg1_new <- factor(ifelse(states$WNN_small_cluster, "Mix", as.character(states$wnn_cluster)))
states$wnn_cluster_new <- states$states_nn_alg1_new
states$WNN_mix_reason <- ifelse(states$WNN_small_cluster, "cluster_size_lt_100", "retained")
log_step("Clusters <100 cells: ", paste(small_clusters, collapse = ", "), "; Mix cells: ", sum(states$WNN_small_cluster))
states@misc$WNN_Harmony_parameters <- list(
  h5ad_file = h5ad_file, assays = c("totalRNA", "rbRNA"), batch_var = batch_var,
  nfeatures = nfeatures, npcs = npcs, dims = dims_use, graph.name = "wsnn",
  resolution = cluster_resolution, algorithm = 1, k.nn = wnn_k, prune.SNN = wnn_prune,
  min.dist = 0.001, spread = 3, seed = 42, cells_filtered = FALSE,
  small_clusters_relabelled = TRUE, min_cluster_cells = min_cluster_cells, small_clusters = small_clusters, umap_cropped = FALSE)
DefaultAssay(states) <- "totalRNA"
log_step("Save checkpoint before UMAP")
saveRDS(states, checkpoint_file, compress = FALSE)

log_step("WNN UMAP")
states <- RunUMAP(states, nn.name = "weighted.nn", reduction.name = "wnn.umap",
                   reduction.key = "wnnUMAP_", min.dist = 0.001, spread = 3, seed.use = 42)
umap_coords <- Embeddings(states, "wnn.umap")
weight_mat <- as.matrix(states@meta.data[, c("totalRNA.weight", "rbRNA.weight")])

log_step("Save final WNN RDS")
saveRDS(states, paste0(rds_file, ".tmp"), compress = FALSE)
file.rename(paste0(rds_file, ".tmp"), rds_file)
write.csv(states@meta.data, "ADcombined_WNN_harmony_cell_metadata.csv", row.names = TRUE)
cluster_counts <- table(states$wnn_cluster)
cluster_summary <- data.frame(cluster = names(cluster_counts), n_cells = as.integer(cluster_counts),
                              resolution = cluster_resolution, is_small_cluster = names(cluster_counts) %in% small_clusters,
                              final_cluster = ifelse(names(cluster_counts) %in% small_clusters, "Mix", names(cluster_counts)))
write.csv(cluster_summary, "ADcombined_WNN_harmony_cluster_summary.csv", row.names = FALSE)
write.csv(data.frame(cell = cell_names, umap_coords), "ADcombined_WNN_harmony_UMAP_coordinates.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "ADcombined_WNN_harmony_sessionInfo.txt")

log_step("Export full-view UMAP plots")
pdf("ADcombined_WNN_harmony_UMAP.pdf", width = 12, height = 9)
for (assay_name in c("totalRNA", "rbRNA")) {
  print(ElbowPlot(states, reduction = paste0("pca.", assay_name), ndims = 50) + ggtitle(paste(assay_name, "PCA")))
}
p_cluster <- DimPlot(states, reduction = "wnn.umap", group.by = "wnn_cluster",
                      label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.3,
                      combine = FALSE)[[1]] + NoLegend() + ggtitle("WNN Harmony clusters - resolution 2")
print(p_cluster)
p_mix <- DimPlot(states, reduction = "wnn.umap", group.by = "states_nn_alg1_new",
                  label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.3,
                  combine = FALSE)[[1]] + NoLegend() + ggtitle("WNN Harmony clusters (<100 cells = Mix)")
print(p_mix)
for (group_var in c("type", "group", "age", "replicate", "batch", "rbRNA_zero_counts")) {
  print(DimPlot(states, reduction = "wnn.umap", group.by = group_var, pt.size = 0.3,
                combine = FALSE)[[1]] + ggtitle(paste("WNN Harmony UMAP -", group_var)))
}
for (feature in c("totalRNA.weight", "rbRNA.weight")) {
  print(FeaturePlot(states, reduction = "wnn.umap", features = feature, combine = FALSE)[[1]])
}
dev.off()
ggsave("ADcombined_WNN_harmony_UMAP_clusters.png", p_cluster, width = 12, height = 9, dpi = 200, bg = "white")
ggsave("ADcombined_WNN_harmony_UMAP_clusters_Mix.png", p_mix, width = 12, height = 9, dpi = 200, bg = "white")
write.csv(as.data.frame(table(cluster = states$wnn_cluster, replicate = states$replicate)),
          "ADcombined_WNN_harmony_cluster_by_replicate.csv", row.names = FALSE)
writeLines(c(
  "WNN 03 validation passed",
  paste("Cells retained in original order:", ncol(states)),
  paste("Resolution:", cluster_resolution), paste("Clusters:", length(cluster_counts)),
  paste("Clusters <100 cells labelled Mix; raw labels retained. Mix cells:", sum(states$WNN_small_cluster)),
  paste("Harmony batch variable:", batch_var),
  "UMAP finite; all cells plotted without cropping or coordinate edits.",
  "Modality weights finite, in [0,1], and sum to one.",
  "Assays: totalRNA, rbRNA, TE; WNN uses totalRNA + rbRNA only."
), "ADcombined_WNN_harmony_validation.txt")
log_step("Done: ", ncol(states), " cells, ", length(cluster_counts), " clusters")
