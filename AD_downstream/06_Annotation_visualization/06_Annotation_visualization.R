rm(list = ls())
options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(ggrepel); library(cowplot)
})
set.seed(42)
code_dir <- Sys.getenv("WNN_CODE_DIR", "")
if (!nzchar(code_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)

  code_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
source(file.path(code_dir, "00_Runtime.R"))
input_rds <- public_rds
out <- file.path(code_dir, "../06_Annotation_visualization/results")
for (d in c("UMAP", "dotplot/pooled"))
  dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
major_order <- c("TEPN", "INH", "DE/MEN", "CHO/PEP", "AC", "OLG", "OPC", "MLG", "CHOR/EPEN", "VAS", "Mix")
old_subtype_order <- c("TEGLU CA1", "TEGLU CA2", "TEGLU CA3", "TEGLU L2/3", "TEGLU L4", "TEGLU L4/5",
  "TEGLU L5", "TEGLU L6", "TEGLU Mix", "DGGRC", "MSN", "INH_Pvalb", "INH_Sst", "INH_Cnr1_Vip",
  "DE/MEN", "CHO/PEP", "OLG1", "OLG2", "OPC", "AC1", "AC2", "AC3", "AC4", "MLG1", "MLG2", "MLG3",
  "CHOR", "EPEN", "Peri/VEC", "Peri/VEC1", "Peri/VEC2", "VLMC", "VSMC", "Mix")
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

states <- readRDS(input_rds)
m <- states@meta.data
cells <- data.frame(cell=colnames(states), sample_id=as.character(m$sample_id),
  replicate=as.character(m$replicate), type=as.character(m$type),
  label2=as.character(m$states_nn_alg1_label2),
  label3=as.character(m$states_nn_alg1_label3), row.names=NULL)

sub_to_major <- unique(cells[cells$label3 != "Mix", c("label3", "label2")])

extra <- setdiff(unique(cells$label3), names(colors_l3))

for (cl in extra) {
  parent <- sub_to_major$label2[match(cl, sub_to_major$label3)]
  siblings <- extra[extra %in% sub_to_major$label3[sub_to_major$label2 == parent]]
  shades <- colorRampPalette(c(colors_l2[parent], "#EEEEEE"))(length(siblings) + 2L)
  colors_l3[cl] <- shades[match(cl, siblings) + 1L]
}
subtype_order <- c(intersect(old_subtype_order, unique(cells$label3)), sort(extra))
major_order <- intersect(major_order, unique(cells$label2))
colors_l2 <- colors_l2[major_order]; colors_l3 <- colors_l3[subtype_order]

markers <- c("Myh11", "Myl9", "Ptgds", "Gjb2", "Rgs5", "Ly6c1", "Abcc9", "Vtn", "Vim", "Rarres2", "Ttr", "Enpp2",
  "Cst7", "Cd9", "Clu", "C4b", "Hexb", "C1qa", "Slc4a4", "Sparc", "Apoe", "Gfap", "Slc1a2", "Gjb6", "Mfge8",
  "Pdgfra", "Cacng4", "Mbp", "Mobp", "Mag", "Mog", "Gng8", "Cadps2", "Prkcd", "Ntng1",
  "Cnr1", "Vip", "Sst", "Pvalb", "Gad2", "Gad1", "Ppp1r1b", "Adora2a", "C1ql2", "Rprm", "Sncb", "Cplx1",
  "Map1a", "Map2", "Rgs4", "Lamp5", "Cux2", "Chgb", "Rgs14", "Wfs1", "Ppp3r1")

umap <- Embeddings(states, "wnn.umap")
cells$UMAP_1 <- umap[, 1]
cells$UMAP_2 <- umap[, 2]

expr <- lapply(setNames(c("totalRNA", "rbRNA"), c("totalRNA", "rbRNA")), function(assay)
  lapply(setNames(c("counts", "data"), c("counts", "data")), function(slot)
    GetAssayData(states, assay = assay, slot = slot)[markers, , drop = FALSE]))
rm(states, m)
invisible(gc())

save_pdf <- function(p, stem, width, height) {
  ggsave(paste0(stem, ".pdf"), p, width = width, height = height,
         device = cairo_pdf, bg = "white", limitsize = FALSE)
}

umap_panel <- function(level) {
  data <- cells[order(cells[[level]] != "Mix", cells[[level]] != "TEGLU Mix"), ]
  pal <- switch(level, label2 = colors_l2, label3 = colors_l3)
  centers <- do.call(rbind, lapply(setdiff(unique(data[[level]]), "Mix"), function(label) {
    x <- data[data[[level]] == label, ]; mid <- c(median(x$UMAP_1), median(x$UMAP_2))
    j <- which.min((x$UMAP_1 - mid[1])^2 + (x$UMAP_2 - mid[2])^2)
    data.frame(UMAP_1 = x$UMAP_1[j], UMAP_2 = x$UMAP_2[j], label = label)
  }))
  ggplot(data, aes(UMAP_1, UMAP_2)) +
    geom_point(aes(color = .data[[level]]), size = .22, alpha = .8) +
    geom_label_repel(data = centers, aes(label = label), size = 3, seed = 42, max.overlaps = Inf,
      min.segment.length = 0, box.padding = .3, label.size = .15) +
    scale_color_manual(values = pal, breaks = names(pal), drop = FALSE) +
    coord_fixed(xlim = range(cells$UMAP_1), ylim = range(cells$UMAP_2)) + theme_classic(base_size = 11) +
    labs(x = "Original global UMAP 1", y = "Original global UMAP 2", color = NULL,
      subtitle = paste(nrow(data), "cells | original coordinates; no UMAP recalculation")) +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
}
for (level in c("label2", "label3")) {
  p <- umap_panel(level) + ggtitle(paste("WNN", level, "| replicate0 + replicate1"))
  save_pdf(p, file.path(out, "UMAP", paste0(level, "_global_UMAP_pooled")), ifelse(level == "label3", 18, 14), 12)
}

cells$condition <- factor(sub("^[0-9]+m", "", cells$type), levels = c("AD", "WT"))
condition_colors <- c(AD = "#e60012", WT = "#00aeef")
set.seed(42)
condition_data <- cells[sample.int(nrow(cells)), ]
p <- ggplot(condition_data, aes(UMAP_1, UMAP_2, color = condition)) +
  geom_point(size = .22, alpha = .8) +
  scale_color_manual(values = condition_colors, breaks = names(condition_colors), drop = FALSE) +
  coord_fixed(xlim = range(cells$UMAP_1), ylim = range(cells$UMAP_2)) + theme_classic(base_size = 11) +
  labs(title = "WNN global UMAP | AD vs WT", color = NULL, x = "Original global UMAP 1", y = "Original global UMAP 2",
    subtitle = paste(nrow(cells), "cells | all ages and both replicates | original coordinates")) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
save_pdf(p, file.path(out, "UMAP/AD_WT_global_UMAP_pooled"), 14, 12)

render_metadata_umaps <- function(cells, out, save_pdf) {
  reps <- c("replicate0", "replicate1")
  types <- c("4mWT", "4mAD", "8mWT", "8mAD", "14mWT", "14mAD")
  samples <- unlist(lapply(reps, function(r) paste(types, r, sep = "_")))

  replicate_colors <- c(replicate0 = "#4E97B5", replicate1 = "#9A6FA7")

  type_colors <- c("4mWT" = "#8FC6D6", "4mAD" = "#E9AA98", "8mWT" = "#509AB7",
    "8mAD" = "#CC746F", "14mWT" = "#286581", "14mAD" = "#9B435A")

  tint <- function(colors, target, amount) {
    rgb <- grDevices::col2rgb(colors) / 255
    grDevices::rgb(rgb[1, ] * (1 - amount) + target * amount,
      rgb[2, ] * (1 - amount) + target * amount, rgb[3, ] * (1 - amount) + target * amount)
  }
  sample_colors <- setNames(c(tint(type_colors[types], 1, .15), tint(type_colors[types], 0, .12)), samples)

  set.seed(42)
  draw_order <- sample.int(nrow(cells))
  data <- cells[draw_order, ]
  configs <- list(
    replicate = list(column = "replicate", palette = replicate_colors, title = "rep0 vs rep1",
      labels = c("rep0", "rep1")),
    sample = list(column = "sample_id", palette = sample_colors, title = "all 12 samples",
      labels = samples))
  for (name in names(configs)) {
    config <- configs[[name]]
    p <- ggplot2::ggplot(data, ggplot2::aes(UMAP_1, UMAP_2, color = .data[[config$column]])) +
      ggplot2::geom_point(size = .22, alpha = .8) +
      ggplot2::scale_color_manual(values = config$palette, breaks = names(config$palette),
        labels = config$labels, drop = FALSE) +
      ggplot2::coord_fixed(xlim = range(cells$UMAP_1), ylim = range(cells$UMAP_2)) +
      ggplot2::theme_classic(base_size = 11) +
      ggplot2::labs(title = paste("WNN global UMAP |", config$title), color = NULL,
        x = "Original global UMAP 1", y = "Original global UMAP 2",
        subtitle = paste(nrow(cells), "cells | replicate0 + replicate1 | original coordinates")) +
      ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1)))
    save_pdf(p, file.path(out, "UMAP", paste0(name, "_global_UMAP_pooled")), 14, 12)
  }
}
render_metadata_umaps(cells, out, save_pdf)

keep <- cells$label2 != "Mix" & !cells$label3 %in% c("Mix", "TEGLU Mix")
mini <- CreateSeuratObject(counts = expr$totalRNA$counts[, keep, drop = FALSE], assay = "totalRNA")
mini <- SetAssayData(mini, assay = "totalRNA", slot = "data", new.data = expr$totalRNA$data[, keep, drop = FALSE])
mini[["rbRNA"]] <- CreateAssayObject(counts = expr$rbRNA$counts[, keep, drop = FALSE])
mini <- SetAssayData(mini, assay = "rbRNA", slot = "data", new.data = expr$rbRNA$data[, keep, drop = FALSE])
mini$subtype <- cells$label3[keep]
dot_order <- old_subtype_order[old_subtype_order %in% unique(mini$subtype)]

plot_dot <- function(dd, max_pct, title, is_te = FALSE) {
  ggplot(dd, aes(id, features.plot, color = avg.exp.scaled, size = pct.exp)) + geom_point() + theme_cowplot() +
    scale_color_gradientn(colors = c("blue", "white", "red"), limits = c(-2, 2), oob = scales::squish,
      name = ifelse(is_te, "TE\n(z-score)", "expression\n(z-score)")) +
    scale_size(range = c(0, 6), limits = c(0, max_pct), name = "% cells") +
    theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, size = 10),
      axis.text.y = element_text(face = "italic", size = 10)) + labs(x = NULL, y = NULL, title = title,
      subtitle = "Current CSV subtypes pooled by name | Mix and TEGLU Mix excluded") +
    guides(color = guide_colorbar(order = 1), size = guide_legend(order = 2))
}

levels_use <- dot_order
Idents(mini) <- factor(mini$subtype, levels = levels_use)

dd <- lapply(c("totalRNA", "rbRNA"), function(assay)
  Seurat::DotPlot(mini, assay = assay, features = markers)$data)
names(dd) <- c("totalRNA", "rbRNA")
max_pct <- max(c(dd$totalRNA$pct.exp, dd$rbRNA$pct.exp))
sums <- lapply(c("totalRNA", "rbRNA"), function(assay) sapply(levels_use, function(label)
  Matrix::rowSums(GetAssayData(mini, assay = assay, slot = "counts")[markers, mini$subtype == label, drop = FALSE])))
te <- sums[[2]] / sums[[1]]
te[!is.finite(te)] <- NA_real_
te_dd <- dd$totalRNA
te_dd$avg.exp <- te[cbind(match(as.character(te_dd$features.plot), rownames(te)),
                         match(as.character(te_dd$id), colnames(te)))]
te_dd$avg.exp.scaled <- ave(te_dd$avg.exp, te_dd$features.plot, FUN = function(x) {
  z <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  z[is.finite(x) & !is.finite(z)] <- 0
  z
})
dd$TE <- te_dd

for (assay in names(dd)) {
  v <- dd[[assay]]
  v$id <- factor(v$id, levels = dot_order)
  v$features.plot <- factor(v$features.plot, levels = markers)
  v <- v[order(v$id, v$features.plot), , drop = FALSE]
  p <- plot_dot(v, max_pct, paste("label3", assay, "pooled", sep = " | "), assay == "TE")
  save_pdf(p, file.path(out, "dotplot/pooled", paste0("label3_", assay)),
           max(10, length(dot_order) * .34 + 3), 16)
}
