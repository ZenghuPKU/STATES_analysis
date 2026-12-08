code_dir <- Sys.getenv('WNN_PROJECT_DIR', '')
if (!nzchar(code_dir)) {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub('^--file=', '', arg))))
}
code_dir <- normalizePath(code_dir)
public_input <- file.path(code_dir, '../states_WT_WNN_celltypes_identification.rds')
annotation_root <- file.path(code_dir, '../05_celltypes_identification')
subcluster_dir <- file.path(annotation_root, 'Subcelltype')

read_states <- function(path) {
  if (grepl('\\.rds$', path, ignore.case = TRUE)) {
    o <- readRDS(path)
  } else {
    e <- new.env(); load(path, envir = e)

    o <- e$states
  }

  o
}

restore_clustering_metadata <- function(o, path, required) {
  if (all(required %in% colnames(o[[]]))) return(o)
  folder <- file.path(code_dir, '../Annotation_inputs')

  md <- read.csv(file.path(folder, 'WNN_clustering_metadata.csv'), colClasses = 'character')

  md <- md[match(colnames(o), md$cell), , drop = FALSE]
  for (field in setdiff(names(md), 'cell')) o[[field]] <- md[[field]]
  o
}

clear_final_annotation <- function(o) {
  fields <- intersect(c('states_wnn_alg1_label3', 'states_nn_alg1_label3',
    'states_nn_alg1_label2', 'WNN_major_final', 'WNN_subtype_review_status'), names(o[[]]))
  for (field in fields) o[[field]] <- NULL
  o@misc$WNN_Subtype_final_annotation <- NULL
  o@misc$WT_WNN_subtype$annotation <- NULL
  o@misc$WT_WNN_subtype$annotation_file <- NULL
  o@misc$WT_WNN_subtype$annotation_is_draft <- NULL
  o
}

save_annotation_object <- function(o, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  temporary <- paste0(path, '.tmp')
  saveRDS(o, temporary)
  file.rename(temporary, path)
}

plot_annotation <- function(o, field, path, colors = NULL) {
  p <- DimPlot(o, reduction = 'wnn.umap', group.by = field, label = TRUE,
    repel = TRUE, pt.size = 0.1) + ggplot2::ggtitle(NULL)
  if (!is.null(colors)) p <- p + ggplot2::scale_color_manual(values = colors)
  ggplot2::ggsave(path, p, width = 9, height = 7)
}

subcluster_counts <- function(raw, params) {
  counts <- as.data.frame(table(cluster = raw), stringsAsFactors = FALSE)
  names(counts)[2] <- 'n_cells'
  counts$automatic_mix <- counts$cluster == 'Mix' |
    (counts$n_cells < params$min_cells_mix & !counts$cluster %in% params$no_subcluster)
  counts
}

final_WNN_major <- function(subtype, original, supplied_major = NULL) {
  dictionary <- c(setNames(rep('AC', 4), paste0('AC', 1:4)), OLG1 = 'OLG', OLG2 = 'OLG',
    INH_Pvalb = 'INH', INH_Sst = 'INH', INH_Cnr1_Vip = 'INH', CHOR = 'CHOR/EPEN', EPEN = 'CHOR/EPEN',
    'Peri/VEC' = 'VAS', VLMC = 'VAS', VSMC = 'VAS', DGGRC = 'TEPN', MSN = 'TEPN',
    MLG = 'MLG', OPC = 'OPC', 'CHO/PEP' = 'CHO/PEP', 'DE/MEN' = 'DE/MEN', Mix = 'Mix')
  resolved <- unname(dictionary[subtype])
  resolved[startsWith(subtype, 'TEGLU ')] <- 'TEPN'
  if (!is.null(supplied_major)) {
    use <- is.na(resolved) & !is.na(supplied_major) & nzchar(trimws(supplied_major))
    resolved[use] <- supplied_major[use]
  }
  resolved[is.na(resolved)] <- as.character(original)[is.na(resolved)]

  resolved
}
