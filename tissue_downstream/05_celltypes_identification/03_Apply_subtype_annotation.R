suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})
options(stringsAsFactors = FALSE, future.globals.maxSize = Inf)
future::plan('sequential')
set.seed(42)
code_dir <- Sys.getenv('WNN_PROJECT_DIR', '')
if (!nzchar(code_dir)) {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub('^--file=', '', arg))))
}
source(file.path(code_dir, '05_celltypes_identification/annotation_helpers.R'))

previous <- file.path(subcluster_dir, 'states_WNN_subclusters_unannotated.rds')
input_file <- if (file.exists(previous)) previous else public_input
annotation_file <- file.path(subcluster_dir, 'WNN_subtype_annotation.csv')

states <- read_states(input_file)
states <- restore_clustering_metadata(states, input_file,
  c('WNN_subcluster_raw', 'WNN_major_before_subclustering'))
cells <- colnames(states)

params <- states@misc$WT_WNN_subtype$parameters

raw <- as.character(states$WNN_subcluster_raw)

counts <- subcluster_counts(raw, params)

annotation <- read.csv(annotation_file, check.names = FALSE, colClasses = 'character')

annotation$subtype <- trimws(annotation$subtype)
unchanged <- annotation$cluster %in% params$no_subcluster

if (!'review_status' %in% names(annotation)) annotation$review_status <- 'manual'
annotation$review_status[unchanged] <- 'unchanged_major'

actual_counts <- counts$n_cells[match(annotation$cluster, counts$cluster)]

annotation$n_cells <- actual_counts

ids <- setNames(rep('Mix', nrow(counts)), counts$cluster)
ids[annotation$cluster] <- annotation$subtype
status <- setNames(rep('automatic_mix', nrow(counts)), counts$cluster)
status[annotation$cluster] <- annotation$review_status
subtype <- unname(ids[raw])
major_csv <- if ('major' %in% names(annotation)) annotation$major[match(raw, annotation$cluster)] else NULL
major <- final_WNN_major(subtype, states$WNN_major_before_subclustering, major_csv)
states$states_wnn_alg1_label3 <- factor(subtype)
states$states_wnn_alg1_label2 <- factor(major)
states$WNN_major_final <- major
states$WNN_subtype_review_status <- unname(status[raw])
states$states_wnn_alg1_label2_new <- ifelse(raw %in% counts$cluster[counts$automatic_mix], 'Mix', raw)

states$states_nn_alg1_label2 <- states$states_wnn_alg1_label2
states$states_nn_alg1_label2_new <- factor(states$states_wnn_alg1_label2_new)
states$states_nn_alg1_label3 <- states$states_wnn_alg1_label3
Idents(states) <- 'states_wnn_alg1_label3'
DefaultAssay(states) <- 'totalRNA'
states@misc$WT_WNN_subtype$annotation <- annotation
states@misc$WT_WNN_subtype$annotation_is_draft <- FALSE
states@misc$WT_WNN_subtype$annotation_file <- normalizePath(annotation_file)
states@misc$WNN_Subtype_final_annotation <- list(file = normalizePath(annotation_file),
  md5 = unname(tools::md5sum(annotation_file)))

dir.create(subcluster_dir, recursive = TRUE, showWarnings = FALSE)
final_file <- file.path(annotation_root, 'states_WT_WNN_celltypes_identification.rds')
save_annotation_object(states, final_file)
write.csv(data.frame(cell = cells, states[[]], row.names = NULL),
  file.path(subcluster_dir, 'WNN_subtype_cell_metadata.csv'), row.names = FALSE)
write.csv(as.data.frame(table(major = major, subtype = subtype, replicate = states$replicate)),
  file.path(subcluster_dir, 'WNN_subtype_counts_by_major_replicate.csv'), row.names = FALSE)
source(file.path(code_dir, '00_Analysis_config.R'))
plot_annotation(states, 'states_wnn_alg1_label2', file.path(subcluster_dir, 'final_label2_UMAP.pdf'),
  if (all(major %in% names(colors_l2))) colors_l2 else NULL)
plot_annotation(states, 'states_wnn_alg1_label3', file.path(subcluster_dir, 'final_label3_UMAP.pdf'),
  if (all(subtype %in% names(colors_l3))) colors_l3 else NULL)
writeLines(capture.output(sessionInfo()), file.path(subcluster_dir, 'annotation_sessionInfo.txt'))
message('Saved: ', final_file)
