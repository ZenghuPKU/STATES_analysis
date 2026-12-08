suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(gridExtra)
})
options(stringsAsFactors = FALSE, future.globals.maxSize = Inf)
code_dir <- Sys.getenv("WNN_CODE_DIR", Sys.getenv("WNN_PROJECT_DIR", ""))
if (!nzchar(code_dir)) {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)

  code_dir <- dirname(dirname(normalizePath(sub("^--file=", "", arg))))
}
code_dir <- normalizePath(code_dir)

previous <- file.path(code_dir, '../02_Normalization_Visualization/states_ADcombined_WNN_harmony.rds')
input <- if (file.exists(previous)) previous else
  file.path(code_dir, '../states_ADcombined_WNN_celltypes_identification.rds')
out <- file.path(code_dir, "../03_Mixfind")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_plot <- function(p, stem, width = 8, height = 6)
  ggsave(paste0(stem, ".png"), p, width = width, height = height, dpi = 300)
read_states <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) return(readRDS(path))
  e <- new.env(); load(path, envir = e); e$states
}
safe_name <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)

states <- read_states(input)
if (!'wnn_cluster' %in% colnames(states[[]])) {
  source(file.path(code_dir, '04_celltypes_identification/annotation_helpers.R'))
  states <- restore_clustering_metadata(states, input, 'wnn_cluster')
}

xy <- Embeddings(states, "wnn.umap")
cluster <- as.character(states$wnn_cluster)

d <- data.frame(UMAP1 = xy[, 1], UMAP2 = xy[, 2], cluster = cluster)
centers <- aggregate(d[c("UMAP1", "UMAP2")], list(cluster = cluster), mean)
k <- match(cluster, centers$cluster)
d$distance <- sqrt((d$UMAP1 - centers$UMAP1[k])^2 + (d$UMAP2 - centers$UMAP2[k])^2)
sizes <- table(cluster)
small <- names(sizes[sizes < 100])

thresholds <- data.frame(cluster = as.character(0:21),
  threshold = c(4.5, 4.5, 5, 5, 4, 5, 4.5, 5, 4, 4, 7.5, 5, 3, 4.5, 4.5, 4.5, 5, 3, 3, 3, 3, 4.5))
if (nzchar(Sys.getenv("WNN_MIX_THRESHOLDS")))
  thresholds <- read.csv(Sys.getenv("WNN_MIX_THRESHOLDS"), colClasses = c(cluster = "character"))

limit <- thresholds$threshold[match(cluster, thresholds$cluster)]
d$is_mix <- cluster %in% small | d$distance > limit

states$distance2centroid_leiden_teglu <- d$distance
states$is_mix_teglu <- factor(ifelse(d$is_mix, "True", "False"))
states$wnn_cluster <- factor(cluster)
states$states_nn_alg1 <- factor(cluster)
states$WNN_small_cluster <- cluster %in% small
states$WNN_mix_reason <- ifelse(cluster %in% small, 'cluster_size_lt_100',
  ifelse(d$is_mix, 'distance_threshold', 'retained'))
states$states_nn_alg1_new <- factor(ifelse(d$is_mix, "Mix", cluster))
states$wnn_cluster_new <- states$states_nn_alg1_new
states@misc$WNN_Mixfind_parameters <- list(assays = c('totalRNA', 'rbRNA'),
  resolution = 2, min_cluster_cells = 100L, cells_filtered = FALSE,
  manual_threshold = setNames(thresholds$threshold, thresholds$cluster))

histogram <- function(x, title, threshold = NULL) {
  p <- ggplot(data.frame(distance = x), aes(distance)) +
    geom_histogram(binwidth = max(diff(range(x))/30, .Machine$double.eps),
      fill = "grey", color = "black") + theme_minimal() + ggtitle(title)
  if (!is.null(threshold)) p <- p + geom_vline(xintercept = threshold, color = "red")
  p
}
p <- ggplot(d, aes(UMAP1, UMAP2, color = cluster)) + geom_point(size = 1) +
  geom_point(data = centers, color = "red", size = 3) + theme_minimal()
save_plot(p, file.path(out, "UMAP_with_Centroids_WNN"), 8, 6)
for (cl in thresholds$cluster) {
  fg <- d[d$cluster == cl, ]
  mid <- centers[centers$cluster == cl, ]
  stem <- file.path(out, paste0("Cluster_", safe_name(cl)))
  threshold <- thresholds$threshold[match(cl, thresholds$cluster)]
  save_plot(histogram(fg$distance, paste("Cluster", cl)), paste0(stem, "_hist_WNN"), 8, 6)
  save_plot(histogram(fg$distance, paste("Cluster", cl), threshold), paste0(stem, "_distance_WNN"), 8, 6)
  background <- ggplot(d, aes(UMAP1, UMAP2)) + geom_point(color = "#111111", size = .5)
  left <- background + geom_point(data = fg, size = .5) +
    geom_point(data = mid, color = "red", size = 3) + ggtitle(paste("Cluster", cl))
  right <- background + geom_point(data = fg, aes(color = distance), size = .5) +
    scale_color_viridis_c() + geom_point(data = mid, color = "red", size = 3)
  save_plot(arrangeGrob(left, right, ncol = 2), paste0(stem, "_umap_combined_WNN"), 12, 6)
}
save_plot(histogram(states$distance2centroid_leiden_teglu, "Overall distance"),
  file.path(out, "Overall_Distance_Distribution_WNN"), 8, 6)
d$is_mix_teglu <- states$is_mix_teglu
d$label <- states$states_nn_alg1_new
p <- ggplot(d, aes(UMAP1, UMAP2, color = is_mix_teglu)) + geom_point(size = .5) +
  scale_color_manual(values = c("False" = "blue", "True" = "red")) + theme_minimal()
save_plot(p, file.path(out, "Combined_UMAP_Mix_Classification_WNN"), 8, 6)
ids <- setdiff(levels(d$label), "Mix")
palette <- setNames(colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(length(ids)), ids)
palette["Mix"] <- "lightgrey"
p <- ggplot(d, aes(UMAP1, UMAP2, color = label)) + geom_point(size = .5) +
  scale_color_manual(values = palette) + theme_minimal()
save_plot(p, file.path(out, "Updated_UMAP_states_wnn_alg1_Lightgrey_WNN"), 8, 6)

output_file <- file.path(out, "states_ADcombined_WNN_mixfind.rds")
saveRDS(states, paste0(output_file, '.tmp'), compress = FALSE)
file.rename(paste0(output_file, ".tmp"), output_file)
write.csv(data.frame(cell = colnames(states), d), file.path(out, "Mix_classification.csv"), row.names = FALSE)
write.csv(thresholds, file.path(out, "manual_thresholds_used.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
