suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# Put the two input RDS files in the working directory under these names.
inputs <- c(
  replicate1 = "replicate1_states_with_plaque_info.rds",
  replicate2 = "replicate2_states_with_plaque_info.rds"
)
output_file <- "14mAD_two_replicate_matrices.rds"

extract_14mAD <- function(path, replicate_name) {
  object <- readRDS(path)
  stopifnot(inherits(object, "Seurat"))
  stopifnot(all(c("totalRNA", "rbRNA") %in% Assays(object)))
  stopifnot(all(c("type", "ring_assignment") %in% colnames(object@meta.data)))

  metadata <- object@meta.data
  cells <- rownames(metadata)[as.character(metadata$type) == "14mAD"]
  stopifnot(length(cells) > 0L)

  counts <- as(
    GetAssayData(object, assay = "totalRNA", layer = "counts")[, cells, drop = FALSE],
    "dgCMatrix"
  )
  data <- as(
    GetAssayData(object, assay = "totalRNA", layer = "data")[, cells, drop = FALSE],
    "dgCMatrix"
  )
  rb <- as(
    GetAssayData(object, assay = "rbRNA", layer = "counts")[, cells, drop = FALSE],
    "dgCMatrix"
  )
  metadata <- metadata[cells, "ring_assignment", drop = FALSE]

  new_names <- paste0(replicate_name, "__", cells)
  colnames(counts) <- colnames(data) <- colnames(rb) <- rownames(metadata) <- new_names
  metadata$replicate_analysis <- replicate_name

  rm(object)
  gc(verbose = FALSE)
  list(meta = metadata, counts = counts, data = data, rb = rb)
}

replicate1 <- extract_14mAD(inputs[["replicate1"]], "replicate1")
replicate2 <- extract_14mAD(inputs[["replicate2"]], "replicate2")

common_genes <- Reduce(intersect, list(
  rownames(replicate1$counts), rownames(replicate1$data), rownames(replicate1$rb),
  rownames(replicate2$counts), rownames(replicate2$data), rownames(replicate2$rb)
))
stopifnot(length(common_genes) > 0L)

combined <- list(
  meta = rbind(replicate1$meta, replicate2$meta),
  counts = cbind(
    replicate1$counts[common_genes, , drop = FALSE],
    replicate2$counts[common_genes, , drop = FALSE]
  ),
  data = cbind(
    replicate1$data[common_genes, , drop = FALSE],
    replicate2$data[common_genes, , drop = FALSE]
  ),
  rb = cbind(
    replicate1$rb[common_genes, , drop = FALSE],
    replicate2$rb[common_genes, , drop = FALSE]
  )
)

saveRDS(
  list(replicate1 = replicate1, replicate2 = replicate2, combined = combined),
  output_file,
  compress = FALSE
)
cat("Saved:", output_file, "\n")
cat("Common genes:", length(common_genes), "\n")
cat("Combined 14mAD cells:", nrow(combined$meta), "\n")
