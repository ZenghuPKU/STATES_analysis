suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})
options(stringsAsFactors = FALSE, future.globals.maxSize = Inf)
future::plan('sequential')
set.seed(42)
code_dir <- Sys.getenv('WNN_CODE_DIR', Sys.getenv('WNN_PROJECT_DIR', ''))
if (!nzchar(code_dir)) {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub('^--file=', '', arg))))
}
source(file.path(code_dir, '04_celltypes_identification/annotation_helpers.R'))

previous <- file.path(code_dir, '../03_Mixfind/states_ADcombined_WNN_mixfind.rds')
input_file <- if (file.exists(previous)) previous else public_input
out <- file.path(annotation_root, 'Major_celltypes')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
states <- read_states(input_file)
states <- restore_clustering_metadata(states, input_file, 'states_nn_alg1_new')
states <- clear_final_annotation(states)
cells <- colnames(states)

DefaultAssay(states) <- 'totalRNA'
Idents(states) <- 'states_nn_alg1_new'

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

major_map <- c(
  "0" = "TEPN",
  "1" = "OLG",
  "2" = "TEPN",
  "3" = "AC",
  "4" = "AC",
  "5" = "VAS",
  "6" = "MLG",
  "7" = "OLG",
  "8" = "TEPN",
  "9" = "INH",
  "10" = "AC",
  "11" = "OLG",
  "12" = "TEPN",
  "13" = "VAS",
  "14" = "CHOR/EPEN",
  "15" = "AC",
  "16" = "TEPN",
  "17" = "CHOR/EPEN",
  "18" = "CHO/PEP",
  "19" = "VAS",
  "20" = "DE/MEN",
  "21" = "OPC",
  "Mix" = "Mix"
)
neuron_cluster_ids <- c(
  "0" = "Neuron",
  "1" = "Non_Neuron",
  "2" = "Neuron",
  "3" = "Non_Neuron",
  "4" = "Non_Neuron",
  "5" = "Non_Neuron",
  "6" = "Non_Neuron",
  "7" = "Non_Neuron",
  "8" = "Neuron",
  "9" = "Neuron",
  "10" = "Non_Neuron",
  "11" = "Non_Neuron",
  "12" = "Neuron",
  "13" = "Non_Neuron",
  "14" = "Non_Neuron",
  "15" = "Non_Neuron",
  "16" = "Neuron",
  "17" = "Non_Neuron",
  "18" = "Neuron",
  "19" = "Non_Neuron",
  "20" = "Neuron",
  "21" = "Non_Neuron",
  "Mix" = "Mix"
)
if (nzchar(Sys.getenv('WNN_MAJOR_ANNOTATION'))) {
  mapping <- read.csv(Sys.getenv('WNN_MAJOR_ANNOTATION'), colClasses = 'character')

  major_map <- setNames(trimws(mapping$major), mapping$cluster)
  major_map['Mix'] <- 'Mix'
}
cluster <- as.character(states$states_nn_alg1_new)

states$states_nn_alg1_label2 <- factor(unname(major_map[cluster]))
if (!nzchar(Sys.getenv('WNN_MAJOR_ANNOTATION'))) {
  states$states_nn_alg1_label1 <- factor(unname(neuron_cluster_ids[cluster]))
} else if ('states_nn_alg1_label1' %in% names(states[[]])) {
  states$states_nn_alg1_label1 <- NULL
}
states$WNN_major_before_subclustering <- as.character(states$states_nn_alg1_label2)
Idents(states) <- 'states_nn_alg1_label2'

plot_annotation(states, 'states_nn_alg1_label2', file.path(out, 'major_celltypes_UMAP.pdf'), colors_l2)
write.csv(data.frame(cluster = names(major_map), major = unname(major_map)),
  file.path(out, 'major_annotation_used.csv'), row.names = FALSE)
write.csv(data.frame(cell = cells, major = states$states_nn_alg1_label2),
  file.path(out, 'major_celltype_metadata.csv'), row.names = FALSE)

save_annotation_object(states, file.path(annotation_root, 'states_ADcombined_WNN_Major_celltype.rds'))
writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
message('Saved major cell types: ', annotation_root)
