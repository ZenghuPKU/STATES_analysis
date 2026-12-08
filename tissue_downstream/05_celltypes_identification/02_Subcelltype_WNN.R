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
suppressPackageStartupMessages({
  library(Matrix)
  library(harmony)
})
previous <- file.path(annotation_root, 'states_WNN_major_celltypes.rds')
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
  batch_field = 'replicate', major_field = 'states_wnn_alg1_label2',
  no_subcluster = c('MLG', 'OPC', 'CHO/PEP', 'DE/MEN'))

tepn_refine_parents <- c('TEPN_0', 'TEPN_1')
cluster_major <- function(o, parent) {
  o@reductions <- list()
  o@graphs <- list()
  o@neighbors <- list()
  o@commands <- list()
  o@misc <- list()

  for (a in c('totalRNA', 'rbRNA')) {
    set.seed(params$seed)
    DefaultAssay(o) <- a
    o <- FindVariableFeatures(o, assay = a, selection.method = 'vst',
      nfeatures = params$nfeatures, verbose = FALSE)
    features <- VariableFeatures(o, assay = a)
    o <- ScaleData(o, assay = a, features = features, verbose = FALSE)
    n_pc <- min(params$npcs, ncol(o) - 1L, length(features) - 1L)

    o <- RunPCA(o, assay = a, features = features, npcs = n_pc,
      reduction.name = paste0('pca.', a), reduction.key = paste0('pca', a, '_'),
      seed.use = params$seed, verbose = FALSE)
    batches <- unique(o@meta.data[[params$batch_field]])
    if (length(batches) > 1L) {
      o <- harmony::RunHarmony(o, group.by.vars = params$batch_field,
        reduction.use = paste0('pca.', a), dims.use = seq_len(n_pc),
        reduction.save = paste0('harmony.', a), project.dim = FALSE,
        theta = params$harmony_theta, max_iter = params$harmony_max_iter, verbose = TRUE)
    } else {
      o[[paste0('harmony.', a)]] <- o[[paste0('pca.', a)]]
      message(parent, ': one batch only; use PCA without Harmony.')
    }
  }

  DefaultAssay(o) <- 'totalRNA'
  set.seed(params$seed)
  o <- FindMultiModalNeighbors(o,
    reduction.list = list('harmony.totalRNA', 'harmony.rbRNA'),
    dims.list = list(params$dims, params$dims),
    modality.weight.name = c('sub.totalRNA.weight', 'sub.rbRNA.weight'),
    weighted.nn.name = 'sub.weighted.nn', knn.graph.name = 'sub.wknn', snn.graph.name = 'sub.wsnn',
    k.nn = params$k.nn, knn.range = min(params$knn.range, ncol(o) - 1L),
    prune.SNN = params$prune.SNN, verbose = TRUE)
  o <- FindClusters(o, graph.name = 'sub.wsnn', resolution = params$resolution,
    algorithm = params$algorithm, random.seed = params$seed, verbose = TRUE)
  o$WNN_subcluster_raw <- paste0(parent, '_', as.character(Idents(o)))
  o@misc$WT_WNN_subtype <- list(parameters = params, parent = parent,
    input = normalizePath(input_file), input_size = file.info(input_file)$size,
    input_mtime = as.numeric(file.info(input_file)$mtime))
  Idents(o) <- 'WNN_subcluster_raw'
  o
}

if (mode %in% c('all', 'cluster', 'restore')) {
  states <- read_states(input_file)
  if (!'WNN_major_before_subclustering' %in% names(states[[]])) {
    if ('states_wnn_alg1_label3' %in% names(states[[]]))
      states <- restore_clustering_metadata(states, input_file, 'WNN_major_before_subclustering')
    else states$WNN_major_before_subclustering <- as.character(states$states_wnn_alg1_label2)
  }
  states <- clear_final_annotation(states)
  cells <- colnames(states)

  major <- as.character(states$WNN_major_before_subclustering)

  states$states_wnn_alg1_label2 <- factor(major)
  if (mode == 'restore') {
    states <- restore_clustering_metadata(states, input_file, c('WNN_subcluster_parent', 'WNN_subcluster_raw'))
    first_level <- setNames(as.character(states$WNN_subcluster_parent), cells)
    raw <- setNames(as.character(states$WNN_subcluster_raw), cells)
  } else {
    raw <- setNames(ifelse(major %in% params$no_subcluster, major, 'Mix'), cells)
    parents <- setdiff(unique(major), c('Mix', params$no_subcluster))
    input_md5 <- unname(tools::md5sum(input_file))
    run_parent <- function(parent, selected_cells) {
      message('Subclustering ', parent, ': ', length(selected_cells), ' cells')
      tag <- gsub('[^[:alnum:]_]', '_', parent)
      cp <- file.path(output_dir, 'checkpoints', paste0(tag, '_subclusters.rds'))
      if (file.exists(cp)) {
        o <- readRDS(cp)
      } else {
        o <- cluster_major(subset(states, cells = selected_cells), parent)
        o@misc$WT_WNN_subtype$input_md5 <- input_md5
        saveRDS(o, cp, compress = FALSE)
      }
      g <- o[['sub.wsnn']]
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
  states$states_wnn_alg1_label2_new <- ifelse(raw %in% counts$cluster[counts$automatic_mix], 'Mix', raw)
  Idents(states) <- 'states_wnn_alg1_label2_new'
  states@misc$WT_WNN_subtype <- list(parameters = params, input = normalizePath(input_file),
    tepn_refine_parents = tepn_refine_parents, clustering_mode = mode,
    child_marker_contrast = 'within first-level parent')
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
  plot_annotation(states, 'states_wnn_alg1_label2_new', file.path(output_dir, 'subclusters_UMAP.pdf'))
  rm(states)
  invisible(gc())
}

if (mode %in% c('all', 'markers')) {
  files <- list.files(file.path(output_dir, 'checkpoints'), '_subclusters.rds$', full.names = TRUE)

  expected <- c('AC', 'CHOR_EPEN', 'INH', 'OLG', 'TEPN', 'VAS', tepn_refine_parents)
  files <- files[sub('_subclusters.rds$', '', basename(files)) %in% expected]
  for (cp in files) {
    o <- readRDS(cp)
    parent <- o@misc$WT_WNN_subtype$parent
    if (parent %in% params$no_subcluster) { rm(o); gc(); next }
    tag <- gsub('[^[:alnum:]_]', '_', parent)
    Idents(o) <- 'WNN_subcluster_raw'
    kept <- names(which(table(Idents(o)) >= params$min_cells_mix))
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
        mk <- mk[mk$p_val < 0.05 & mk$avg_log2FC > 0, , drop = FALSE]
        mk$gene <- rownames(mk)
        mk$cluster <- rep(cl, nrow(mk))
        result[[cl]] <- mk
      }
      markers <- bind_rows(result)
      if (!nrow(markers)) markers <- data.frame(p_val = numeric(), avg_log2FC = numeric(),
        pct.1 = numeric(), pct.2 = numeric(), p_val_adj = numeric(), gene = character(), cluster = character())
      write.csv(markers, outfile, row.names = FALSE)
      top20 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 20, with_ties = FALSE) %>% ungroup()
      write.csv(top20, topfile, row.names = FALSE)
    }
    rm(o)
    invisible(gc())
  }
}
writeLines(capture.output(sessionInfo()), file.path(output_dir, 'sessionInfo.txt'))
message('Completed ', mode, '. Review markers and fill WNN_subtype_annotation_template.csv; ',
  'save the reviewed table as WNN_subtype_annotation.csv before running 03_Apply_subtype_annotation.R.')
