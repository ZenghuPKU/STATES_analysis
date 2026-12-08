code_dir <- Sys.getenv('WNN_CODE_DIR', Sys.getenv('WNN_PROJECT_DIR', ''))
if (!nzchar(code_dir)) {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub('^--file=', '', arg))))
}
code_dir <- normalizePath(code_dir)
public_input <- file.path(code_dir, '../states_ADcombined_WNN_celltypes_identification.rds')
annotation_root <- file.path(code_dir, '../04_celltypes_identification')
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
    'states_wnn_alg1_label2', 'WNN_major_final', 'WNN_subtype_review_status'), names(o[[]]))
  for (field in fields) o[[field]] <- NULL
  o@misc$WNN_Subtype_final_annotation <- NULL
  o@misc$WNN_Subtype_parameters$annotation <- NULL
  o@misc$WNN_Subtype_parameters$annotation_file <- NULL
  o@misc$WNN_Subtype_parameters$annotation_is_draft <- NULL
  o
}

save_annotation_object <- function(o, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  temporary <- paste0(path, '.tmp')
  saveRDS(o, temporary, compress = FALSE)
  file.rename(temporary, path)
}

plot_annotation <- function(o, field, path, colors = NULL) {

  many_groups <- length(unique(o[[field]][, 1])) > 40L
  p <- DimPlot(o, reduction = 'wnn.umap', group.by = field, label = TRUE,
    label.size = if (many_groups) 2 else 3, repel = TRUE, pt.size = 0.1,
    raster = TRUE, combine = FALSE)[[1]] + ggplot2::ggtitle(NULL)
  if (many_groups) p <- p + ggplot2::theme(legend.position = 'none')
  if (!is.null(colors)) p <- p + ggplot2::scale_color_manual(values = colors)
  ggplot2::ggsave(path, p, width = if (many_groups) 14 else 9,
    height = if (many_groups) 10 else 7)
}

subcluster_counts <- function(raw, params) {
  counts <- as.data.frame(table(cluster = raw), stringsAsFactors = FALSE)
  names(counts)[2] <- 'n_cells'
  counts$automatic_mix <- counts$cluster == 'Mix' |
    counts$n_cells < params$min_cells_mix
  counts
}

final_AD_major <- function(subtype, original) {
  result <- as.character(original)
  result[subtype == 'Mix'] <- 'Mix'

  result
}

colors_l2 <- c(OPC = "#667872", "DE/MEN" = "#b274e8", "CHO/PEP" = "#97f4f7", OLG = "#e6db17",
  "CHOR/EPEN" = "#F1B2E9", TEPN = "#6C9F35", MLG = "#8597c6", VAS = "#17BED0",
  INH = "#3182BD", AC = "#FDC06F", Mix = "#F5F5F5")
colors_l3 <- c(AC1 = "#ccba33", AC2 = "#ffbe85", AC3 = "#f0dea3", AC4 = "#e3782b", CHOR = "#7f52a9",
  EPEN = "#c4b0d4", "CHO/PEP" = "#97f4f7", INH_Sst = "#96abeb", INH_Pvalb = "#96cad4",
  INH_Cnr1_Vip = "#a8e1eb", MLG1 = "#A9B4D8", MLG2 = "#8597C6", MLG3 = "#6274A3", OPC = "#667872",
  OLG1 = "#e4f768", OLG2 = "#e6db17", VLMC = "#1f76b3", VSMC = "#00aeef", "Peri/VEC" = "#d3a59c",
  "Peri/VEC1" = "#9ECAE1", "Peri/VEC2" = "#08519C", "DE/MEN" = "#b274e8", MSN = "#D96DA1",
  DGGRC = "#a6e8a6", "TEGLU CA1" = "#77ed8f", "TEGLU CA2" = "#82ad2d", "TEGLU CA3" = "#28330b",
  "TEGLU L2/3" = "#cbfc60", "TEGLU L4" = "#96db00", "TEGLU L4/5" = "#04b361", "TEGLU L5" = "#40d102",
  "TEGLU L6" = "#32a630", "TEGLU Mix" = "#c5fcc5", Mix = "#F5F5F5")
