suppressPackageStartupMessages({
  library(Seurat)
  library(anndata)
  library(Matrix)
  library(ggplot2)
  library(harmony)
})
options(stringsAsFactors = FALSE, future.globals.maxSize = Inf)
code_dir <- Sys.getenv("WNN_PROJECT_DIR", "")
if (!nzchar(code_dir)) {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub("^--file=", "", arg))))
}
future::plan("sequential")
set.seed(42)
code_dir <- normalizePath(code_dir)
h5ad_file <- file.path(code_dir, "../input.h5ad")

out <- file.path(code_dir, "../03_Normalization_Visualization")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_plot <- function(p, stem, width = 8, height = 6)
  ggsave(paste0(stem, ".png"), p, width = width, height = height, dpi = 300)

ad <- read_h5ad(h5ad_file)
metadata <- as.data.frame(ad$obs)
keep <- as.logical(ad$var$highly_variable)
genes <- rownames(ad$var)[keep]
cells <- rownames(metadata)

read_layer <- function(name) {
  x <- t(ad$layers[[name]][, keep, drop = FALSE])
  if (inherits(x, "sparseMatrix")) x <- as(x, "dgCMatrix")

  dimnames(x) <- list(genes, cells)
  x
}
states <- CreateSeuratObject(CreateAssayObject(counts = read_layer("raw")),
  meta.data = metadata, assay = "totalRNA")
states[["rbRNA"]] <- CreateAssayObject(counts = read_layer("ribomap"))

counts <- GetAssayData(states, assay = "totalRNA", slot = "counts")

scale_factor <- median(Matrix::colSums(counts))
states <- NormalizeData(states, assay = "totalRNA", normalization.method = "RC",
  scale.factor = scale_factor, verbose = FALSE)
norm <- GetAssayData(states, assay = "totalRNA", slot = "data")
te <- read_layer("TE")

states <- SetAssayData(states, assay = "totalRNA", slot = "data", new.data = log1p(norm))
states <- SetAssayData(states, assay = "rbRNA", slot = "data", new.data = log1p(norm * te))
states$rbRNA_zero_counts <- Matrix::colSums(GetAssayData(states, assay = "rbRNA", slot = "counts")) == 0
rm(ad, counts, norm, te); invisible(gc())

for (assay in c("totalRNA", "rbRNA")) {
  DefaultAssay(states) <- assay
  states <- FindVariableFeatures(states, selection.method = "vst", nfeatures = 1500, verbose = FALSE)
  states <- ScaleData(states, features = rownames(states), verbose = FALSE)
  states <- RunPCA(states, features = VariableFeatures(states), npcs = 100,
    reduction.name = paste0("pca.", assay), reduction.key = paste0("pca", assay, "_"),
    seed.use = 42, verbose = FALSE)
  states <- RunHarmony(states, group.by.vars = "replicate", reduction.use = paste0("pca.", assay),
    dims.use = 1:100, reduction.save = paste0("harmony.", assay), project.dim = FALSE)
}

states <- FindMultiModalNeighbors(states,
  reduction.list = list("harmony.totalRNA", "harmony.rbRNA"), dims.list = list(1:25, 1:25),
  k.nn = 20, prune.SNN = 1/15, modality.weight.name = c("totalRNA.weight", "rbRNA.weight"))
states <- RunUMAP(states, nn.name = "weighted.nn", reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_", min.dist = 0.001, spread = 3, seed.use = 42)
states <- FindClusters(states, graph.name = "wsnn", resolution = 0.5, algorithm = 1, random.seed = 42)
states$wnn_cluster <- Idents(states)
DefaultAssay(states) <- "totalRNA"
w <- as.matrix(states@meta.data[, c("totalRNA.weight", "rbRNA.weight")])

states@misc$WNN_Harmony_parameters <- list(nfeatures = 1500, npcs = 100, harmony_dims = 1:100,
  wnn_dims = 1:25, batch_var = "replicate", k.nn = 20, prune.SNN = 1/15,
  resolution = 0.5, algorithm = 1, min.dist = 0.001, spread = 3, seed = 42,
  normalization_scale_factor = scale_factor, input = normalizePath(h5ad_file))

for (field in c("wnn_cluster", "replicate", "totalRNA.weight", "rbRNA.weight")) {
  p <- if (grepl("weight$", field)) FeaturePlot(states, reduction = "wnn.umap", features = field) else
    DimPlot(states, reduction = "wnn.umap", group.by = field, label = field == "wnn_cluster")
  save_plot(p, file.path(out, paste0("WT_WNN_Harmony_", field)), 7, 6)
}
saveRDS(states, file.path(out, "states_WT_WNN_harmony_output.rds"))
save(states, file = file.path(out, "states_WT_WNN_harmony_output.RData"))
write.csv(states@meta.data, file.path(out, "WT_WNN_Harmony_cell_metadata.csv"))
write.csv(data.frame(cell = cells, Embeddings(states, "wnn.umap")),
  file.path(out, "WT_WNN_Harmony_UMAP_coordinates.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
