suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})
options(stringsAsFactors = FALSE, future.globals.maxSize = Inf)
future::plan('sequential')

RhpcBLASctl::blas_set_num_threads(2L)
RhpcBLASctl::omp_set_num_threads(2L)
set.seed(42)
code_dir <- Sys.getenv('WNN_CODE_DIR', Sys.getenv('WNN_PROJECT_DIR', ''))
if (!nzchar(code_dir)) {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub('^--file=', '', arg))))
}
source(file.path(code_dir, '04_celltypes_identification/annotation_helpers.R'))
suppressPackageStartupMessages({
  library(Matrix)
  library(harmony)
})
previous <- file.path(annotation_root, 'states_ADcombined_WNN_Major_celltype.rds')
input_file <- if (file.exists(previous)) previous else public_input
output_dir <- subcluster_dir
for (folder in c(output_dir, file.path(output_dir, c('checkpoints', 'markers'))))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else 'all'

params <- list(nfeatures = 1500L, npcs = 50L, dims = 1:25,
  harmony_theta = 2, harmony_dims = 1:50, harmony_max_iter = 10L,
  k.nn = 20L, knn.range = 200L, prune.SNN = 1/15,
  resolution = 1, algorithm = 1L, seed = 42L, min_cells_mix = 100L,
  batch_field = 'replicate', major_field = 'states_nn_alg1_label2',
  no_subcluster = c('OPC', 'CHO/PEP', 'DE/MEN'))

tepn_refine_parents <- c('TEPN_0', 'TEPN_3', 'TEPN_7')
cluster_major <- function(o, parent) {
  tag <- gsub('[^[:alnum:]_]', '_', parent)
  key_tag <- if (parent %in% tepn_refine_parents) gsub('_', '', tag) else tag
  o@reductions <- list()
  o@graphs <- list()
  o@neighbors <- list()
  o@commands <- list()
  o@misc <- list()

  set.seed(params$seed)
  for (assay_use in c('totalRNA', 'rbRNA')) {
    DefaultAssay(o) <- assay_use
    o <- FindVariableFeatures(o, assay = assay_use, selection.method = 'vst',
      nfeatures = params$nfeatures, verbose = FALSE)
    features <- VariableFeatures(o, assay = assay_use)
    o <- ScaleData(o, assay = assay_use, features = features, verbose = FALSE)
    o <- RunPCA(o, assay = assay_use, features = features, npcs = params$npcs,
      reduction.name = paste0('pca.', assay_use, '.', tag),
      reduction.key = paste0('pca', assay_use, key_tag, '_'), seed.use = params$seed, verbose = FALSE)
  }
  DefaultAssay(o) <- 'totalRNA'
  for (assay_use in c('totalRNA', 'rbRNA')) {
    set.seed(params$seed)
    o <- harmony::RunHarmony(o, group.by.vars = 'replicate',
      reduction.use = paste0('pca.', assay_use, '.', tag), dims.use = params$harmony_dims,
      reduction.save = paste0('harmony.', assay_use, '.', tag), project.dim = FALSE,
      theta = params$harmony_theta, max_iter = params$harmony_max_iter, verbose = TRUE)
  }

  set.seed(params$seed)
  o <- FindMultiModalNeighbors(o,
    reduction.list = list(paste0('harmony.totalRNA.', tag), paste0('harmony.rbRNA.', tag)),
    dims.list = list(params$dims, params$dims), k.nn = params$k.nn,
    knn.range = params$knn.range, prune.SNN = params$prune.SNN,
    modality.weight.name = c(paste0('totalRNA.', tag, '.weight'), paste0('rbRNA.', tag, '.weight')),
    weighted.nn.name = paste0(tag, '.weighted.nn'), knn.graph.name = paste0(tag, '.wknn'),
    snn.graph.name = paste0(tag, '.wsnn'), verbose = TRUE)
  o <- FindClusters(o, graph.name = paste0(tag, '.wsnn'), resolution = params$resolution,
    algorithm = params$algorithm, random.seed = params$seed, verbose = TRUE)
  o$WNN_subcluster_raw <- paste0(parent, '_', as.character(Idents(o)))
  Idents(o) <- 'WNN_subcluster_raw'
  o@misc$WNN_subclustering <- list(parameters = params, parent = parent,
    runtime = list(blas_threads = RhpcBLASctl::blas_get_num_procs(),
      omp_threads = RhpcBLASctl::omp_get_max_threads()))
  o
}

if (mode %in% c('all', 'cluster', 'restore')) {
  states <- read_states(input_file)
  if (!'WNN_major_before_subclustering' %in% names(states[[]])) {

    if ('states_nn_alg1_label3' %in% names(states[[]]))
      states <- restore_clustering_metadata(states, input_file, 'WNN_major_before_subclustering')
    else states$WNN_major_before_subclustering <- as.character(states$states_nn_alg1_label2)
  }
  states <- clear_final_annotation(states)
  cells <- colnames(states)

  major <- as.character(states$WNN_major_before_subclustering)

  states$states_nn_alg1_label2 <- factor(major)
  if (mode == 'restore') {
    states <- restore_clustering_metadata(states, input_file, c('WNN_subcluster_parent', 'WNN_subcluster_raw'))
    first_level <- setNames(as.character(states$WNN_subcluster_parent), cells)
    raw <- setNames(as.character(states$WNN_subcluster_raw), cells)
  } else {
    raw <- setNames(ifelse(major %in% params$no_subcluster, major, 'Mix'), cells)
    parents <- c('MLG', setdiff(unique(major), c('Mix', 'MLG', params$no_subcluster)))
    input_md5 <- unname(tools::md5sum(input_file))
    run_parent <- function(parent, selected_cells) {
      message('Subclustering ', parent, ': ', length(selected_cells), ' cells')
      tag <- gsub('[^[:alnum:]_]', '_', parent)
      cp <- file.path(output_dir, 'checkpoints', paste0(tag, '_subclusters.rds'))
      if (file.exists(cp)) {
        o <- readRDS(cp)

      } else {
        o <- cluster_major(subset(states, cells = selected_cells), parent)
        o@misc$WNN_subclustering$input_md5 <- input_md5
        saveRDS(o, cp, compress = FALSE)
      }
      g <- o[[paste0(tag, '.wsnn')]]
      isolated <- Matrix::rowSums(g) - Matrix::diag(g) < 1e-12
      qc <- aggregate(cbind(n_cells = rep(1L, ncol(o)), n_graph_isolated = as.integer(isolated)),
        by = list(cluster = o$WNN_subcluster_raw), FUN = sum)
      qc$graph_isolated_pct <- round(100 * qc$n_graph_isolated / qc$n_cells, 1)
      write.csv(qc, file.path(output_dir, paste0(tag, '_cluster_graph_QC.csv')), row.names = FALSE)
      write.csv(data.frame(cell = selected_cells, cluster = o$WNN_subcluster_raw,
        replicate = o@meta.data[[params$batch_field]]),
        file.path(output_dir, paste0(tag, '_cell_clusters.csv')), row.names = FALSE)
      as.character(o$WNN_subcluster_raw)
    }
    for (parent in parents) {
      selected_cells <- cells[major == parent]
      raw[selected_cells] <- run_parent(parent, selected_cells)
      invisible(gc())
    }
    first_level <- raw
    for (parent in tepn_refine_parents) {
      selected_cells <- cells[first_level == parent]

      raw[selected_cells] <- run_parent(parent, selected_cells)
      invisible(gc())
    }
  }

  states$WNN_subcluster_parent <- unname(first_level[cells])
  states$WNN_subcluster_raw <- unname(raw[cells])
  counts <- subcluster_counts(raw, params)
  states$states_nn_alg1_label2_new <- ifelse(raw %in% counts$cluster[counts$automatic_mix], 'Mix', raw)
  Idents(states) <- 'states_nn_alg1_label2_new'
  states@misc$WNN_Subtype_parameters <- c(params, list(input = normalizePath(input_file),
    TEPN_refine_parents = tepn_refine_parents, clustering_mode = mode,
    child_marker_contrast = 'within first-level parent'))
  write.csv(counts, file.path(output_dir, 'WNN_subcluster_counts.csv'), row.names = FALSE)
  write.csv(data.frame(cell = cells, major_before = major, parent = first_level, cluster = raw),
    file.path(output_dir, 'WNN_subcluster_cell_metadata.csv'), row.names = FALSE)
  annotation <- counts[!counts$automatic_mix, c('cluster', 'n_cells')]
  annotation$major <- major[match(annotation$cluster, raw)]
  unchanged <- annotation$cluster %in% params$no_subcluster
  annotation$subtype <- ifelse(unchanged, annotation$cluster, '')
  annotation$review_status <- ifelse(unchanged, 'unchanged_major', 'pending')
  annotation$note <- ''

  write.csv(annotation, file.path(output_dir, 'WNN_subtype_annotation_template.csv'), row.names = FALSE)
  dput(c(params, list(tepn_refine_parents = tepn_refine_parents)), file.path(output_dir, 'parameters.R'))

  save_annotation_object(states, file.path(output_dir, 'states_WNN_subclusters_unannotated.rds'))
  plot_annotation(states, 'states_nn_alg1_label2_new', file.path(output_dir, 'subclusters_UMAP.pdf'))
  rm(states)
  invisible(gc())
}

if (mode %in% c('all', 'markers')) {
  files <- list.files(file.path(output_dir, 'checkpoints'), '_subclusters.rds$', full.names = TRUE)

  expected <- c('MLG', 'AC', 'CHOR_EPEN', 'INH', 'OLG', 'TEPN', 'VAS', tepn_refine_parents)
  files <- files[sub('_subclusters.rds$', '', basename(files)) %in% expected]
  for (cp in files) {
    o <- readRDS(cp)
    parent <- o@misc$WNN_subclustering$parent
    if (parent %in% params$no_subcluster) { rm(o); gc(); next }
    tag <- gsub('[^[:alnum:]_]', '_', parent)
    Idents(o) <- 'WNN_subcluster_raw'
    kept <- setdiff(names(which(table(Idents(o)) >= params$min_cells_mix)), tepn_refine_parents)
    for (a in c('totalRNA', 'rbRNA')) {
      outfile <- file.path(output_dir, 'markers', paste0(tag, '_', a, '_markers.csv'))
      topfile <- file.path(output_dir, 'markers', paste0(tag, '_', a, '_top20.csv'))
      if (file.exists(outfile) && file.exists(topfile) && file.info(outfile)$mtime >= file.info(cp)$mtime) next
      result <- list()
      for (cl in kept) {
        message(Sys.time(), ' Markers ', cl, ' / ', a)
        if (sum(Idents(o) != cl) < 3L) next
        mk <- FindMarkers(o, ident.1 = cl, assay = a, slot = 'data', test.use = 'wilcox',
          only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.1, random.seed = params$seed, densify = FALSE)

        if (!nrow(mk)) next
        mk <- mk[order(mk$p_val, -mk$avg_log2FC), , drop = FALSE]
        mk <- mk[mk$p_val < 0.05 & mk$avg_log2FC > 0, , drop = FALSE]
        mk$cluster <- rep(cl, nrow(mk))
        mk$gene <- rownames(mk)
        result[[cl]] <- mk
      }
      markers <- bind_rows(result)
      if (!nrow(markers)) markers <- data.frame(p_val = numeric(), avg_log2FC = numeric(),
        pct.1 = numeric(), pct.2 = numeric(), p_val_adj = numeric(), cluster = character(), gene = character())
      write.csv(markers, outfile, row.names = FALSE)
      top20 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 20, with_ties = FALSE) %>% ungroup()
      write.csv(top20, topfile, row.names = FALSE)
    }
    rm(o)
    invisible(gc())
  }
}

if (mode %in% c('all', 'markers')) {
  for (assay_use in c('totalRNA', 'rbRNA')) {
    tables <- lapply(c('TEPN', tepn_refine_parents), function(parent) {
      file <- file.path(output_dir, 'markers', paste0(parent, '_', assay_use, '_markers.csv'))
      x <- read.csv(file)
      if (parent == 'TEPN') x <- x[!grepl('^TEPN_[0-9]+_', x$cluster), , drop = FALSE]
      x
    })
    markers <- bind_rows(tables)
    top20 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 20, with_ties = FALSE) %>% ungroup()
    write.csv(markers, file.path(output_dir, 'markers', paste0('TEPN_', assay_use, '_markers.csv')), row.names = FALSE)
    write.csv(top20, file.path(output_dir, 'markers', paste0('TEPN_', assay_use, '_top20.csv')), row.names = FALSE)
  }
}
writeLines(c(paste('BLAS threads:', RhpcBLASctl::blas_get_num_procs()),
  paste('OpenMP threads:', RhpcBLASctl::omp_get_max_threads()), capture.output(sessionInfo())),
  file.path(output_dir, 'sessionInfo.txt'))
message('Completed ', mode, '. Review markers and fill WNN_subtype_annotation_template.csv; ',
  'save the reviewed table as WNN_subtype_annotation.csv before running 03_Apply_subtype_annotation.R.')
