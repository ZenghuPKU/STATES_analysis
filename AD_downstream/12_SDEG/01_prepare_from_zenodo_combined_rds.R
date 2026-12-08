suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

input_file <- "states_ADcombined_WNN_celltypes_identification_with_ring.rds"
output_file <- "14mAD_two_replicate_matrices.rds"

object <- readRDS(input_file)
stopifnot(inherits(object, "Seurat"))
stopifnot(all(c("totalRNA", "rbRNA") %in% Assays(object)))
stopifnot(all(c("type", "replicate", "ring_assignment") %in% colnames(object@meta.data)))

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

metadata <- metadata[cells, c("ring_assignment", "replicate"), drop = FALSE]
replicate_map <- c(replicate0 = "replicate1", replicate1 = "replicate2")
metadata$replicate_analysis <- unname(
  replicate_map[as.character(metadata$replicate)]
)
stopifnot(!anyNA(metadata$replicate_analysis))
metadata$replicate <- NULL

combined <- list(meta = metadata, counts = counts, data = data, rb = rb)
stopifnot(identical(rownames(metadata), colnames(counts)))
stopifnot(identical(colnames(counts), colnames(data)))
stopifnot(identical(colnames(counts), colnames(rb)))

saveRDS(list(combined = combined), output_file, compress = FALSE)
write.csv(
  as.data.frame(table(
    replicate = metadata$replicate_analysis,
    ring = metadata$ring_assignment,
    useNA = "ifany"
  )),
  "14mAD_replicate_ring_cell_counts.csv",
  row.names = FALSE
)
cat("Input:", input_file, "\n")
cat("Saved:", output_file, "\n")
cat("14mAD cells:", length(cells), "\n")
cat("Genes:", nrow(counts), "\n")
print(table(metadata$replicate_analysis, metadata$ring_assignment, useNA = "ifany"))
