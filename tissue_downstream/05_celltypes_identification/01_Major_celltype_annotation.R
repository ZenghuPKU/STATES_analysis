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

previous <- file.path(code_dir, '../04_Mixfind/states_mixsfind_WNN.rds')
input_file <- if (file.exists(previous)) previous else public_input
out <- file.path(annotation_root, 'Major_celltypes')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
states <- read_states(input_file)
states <- restore_clustering_metadata(states, input_file, 'states_wnn_alg1_new')
states <- clear_final_annotation(states)
cells <- colnames(states)

DefaultAssay(states) <- 'totalRNA'
Idents(states) <- 'states_wnn_alg1_new'

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else 'all'

if (mode == 'all') {
  markers <- FindAllMarkers(states, assay = 'totalRNA', slot = 'data', test.use = 'wilcox',
    only.pos = TRUE, logfc.threshold = 0.1, min.pct = 0.25, random.seed = 42)
  markers <- markers %>% select(gene, everything()) %>% filter(p_val < 0.05)
  top10 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10) %>% ungroup()
  write.csv(markers, file.path(out, 'major_celltype_markers.csv'), row.names = FALSE)
  write.csv(top10, file.path(out, 'major_celltype_top10_markers.csv'), row.names = FALSE)
}

major_map <- c('0' = 'TEPN', '1' = 'TEPN', '2' = 'OLG', '3' = 'AC', '4' = 'VAS',
  '5' = 'INH', '6' = 'TEPN', '7' = 'TEPN', '8' = 'MLG', '9' = 'TEPN', '10' = 'VAS',
  '11' = 'TEPN', '12' = 'CHOR/EPEN', '13' = 'VAS', '14' = 'CHOR/EPEN',
  '15' = 'OPC', '16' = 'DE/MEN', '17' = 'CHO/PEP', 'Mix' = 'Mix')
if (nzchar(Sys.getenv('WNN_MAJOR_ANNOTATION'))) {
  mapping <- read.csv(Sys.getenv('WNN_MAJOR_ANNOTATION'), colClasses = 'character')

  major_map <- setNames(trimws(mapping$major), mapping$cluster)
  major_map['Mix'] <- 'Mix'
}
cluster <- as.character(states$states_wnn_alg1_new)

states$states_wnn_alg1_label2 <- factor(unname(major_map[cluster]))
states$WNN_major_before_subclustering <- as.character(states$states_wnn_alg1_label2)
Idents(states) <- 'states_wnn_alg1_label2'

source(file.path(code_dir, '00_Analysis_config.R'))
plot_annotation(states, 'states_wnn_alg1_label2', file.path(out, 'major_celltypes_UMAP.pdf'), colors_l2)
write.csv(data.frame(cluster = names(major_map), major = unname(major_map)),
  file.path(out, 'major_annotation_used.csv'), row.names = FALSE)
write.csv(data.frame(cell = cells, major = states$states_wnn_alg1_label2),
  file.path(out, 'major_celltype_metadata.csv'), row.names = FALSE)

save_annotation_object(states, file.path(annotation_root, 'states_WNN_major_celltypes.rds'))
writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
message('Saved major cell types: ', annotation_root)
