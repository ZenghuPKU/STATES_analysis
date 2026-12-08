rm(list = ls())
options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(ggrepel); library(cowplot)
})
set.seed(42)
project_dir <- Sys.getenv("WNN_PROJECT_DIR", "")
if (!nzchar(project_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)

  project_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
project_dir <- normalizePath(project_dir)
input_rds <- file.path(project_dir, "../states_WT_WNN_celltypes_identification.rds")
out <- file.path(project_dir, "../06_Annotation_visualization/results")

dir.create(out, recursive = TRUE, showWarnings = FALSE)

major_order <- c("TEPN", "INH", "DE/MEN", "CHO/PEP", "OLG", "OPC", "AC", "MLG", "CHOR/EPEN", "VAS",
  "Mix")
subtype_display_order <- c("TEGLU CA1", "TEGLU CA2", "TEGLU CA3", "TEGLU L2/3", "TEGLU L4", "TEGLU L4/5",
  "TEGLU L5", "TEGLU L6", "TEGLU Mix", "DGGRC", "MSN", "INH_Pvalb", "INH_Sst", "INH_Cnr1_Vip",
  "DE/MEN", "CHO/PEP", "OLG1", "OLG2", "OPC", "AC1", "AC2", "AC3", "AC4", "MLG",
  "CHOR", "EPEN", "Peri/VEC", "Peri/VEC1", "Peri/VEC2", "VLMC", "VSMC", "Mix")
source(file.path(project_dir,'00_Analysis_config.R'))

states <- readRDS(input_rds)
m <- states@meta.data
cells <- data.frame(cell = colnames(states), replicate = as.character(m$replicate),
  label2 = as.character(m$states_wnn_alg1_label2),
  label3 = as.character(m$states_wnn_alg1_label3), row.names = NULL)

sub_to_major <- unique(cells[cells$label3 != "Mix", c("label3", "label2")])

extra <- setdiff(unique(cells$label3), names(colors_l3))

for (cl in extra) {
  parent <- sub_to_major$label2[match(cl, sub_to_major$label3)]
  siblings <- extra[extra %in% sub_to_major$label3[sub_to_major$label2 == parent]]
  shades <- colorRampPalette(c(colors_l2[parent], "#EEEEEE"))(length(siblings) + 2L)
  colors_l3[cl] <- shades[match(cl, siblings) + 1L]
}
subtype_order <- c(intersect(subtype_display_order, unique(cells$label3)), sort(extra))
major_order <- intersect(major_order, unique(cells$label2))
colors_l2 <- colors_l2[major_order]; colors_l3 <- colors_l3[subtype_order]

markers_l3 <- c("Myh11", "Myl9", "Ptgds", "Gjb2", "Rgs5", "Ly6c1", "Vim", "Rarres2", "Ttr", "Enpp2",
  "Hexb", "C1qa", "Slc6a11", "Sparc", "Clu", "Gstm1", "Apoe", "Slc1a2", "Mertk", "Mfge8",
  "Pdgfra", "Cacng4", "Mbp", "Mobp", "Mag", "Mog", "Gng8", "Cadps2", "Prkcd", "Ntng1",
  "Cnr1", "Vip", "Sst", "Pvalb", "Gad2", "Gad1", "Ppp1r1b", "Adora2a", "C1ql2", "Rprm",
  "Sncb", "Cplx1", "Map1a", "Map2", "Rgs4", "Lamp5", "Cux2", "Chgb", "Rgs14", "Wfs1",
  "Ppp3r1")
markers_l2 <- c("Flt1", "Ly6c1", "Ly6e", "Ptgds", "Rgs5", "Rarres2", "Clic6", "Folr1", "Enpp2", "Ttr",
  "Ctss", "C1qc", "Csf1r", "C1qa", "Hexb", "Clu", "Mt2", "Atp1b2", "Gja1", "Aldoc",
  "Cacng4", "Olig2", "Sox10", "Pdgfra", "Ptprz1", "Trf", "Cnp", "Fth1", "Mobp", "Plp1",
  "Resp18", "Hap1", "Cadps2", "Gng8", "Tac2", "Tubb5", "Ntng1", "Prkcd", "Sparc", "Sparcl1",
  "Npy", "Sst", "Pvalb", "Gad2", "Gad1", "Hpca", "Nell2", "Mapk1", "Ppp3r1", "Nrgn")
markers <- unique(c(markers_l2, markers_l3))

umap <- Embeddings(states, "wnn.umap")

cells$UMAP_1 <- umap[, 1]; cells$UMAP_2 <- umap[, 2]

available <- Reduce(intersect, lapply(c("totalRNA", "rbRNA"), function(assay) rownames(states[[assay]])))
all_genes <- intersect(markers, available)

expr <- lapply(setNames(c("totalRNA", "rbRNA"), c("totalRNA", "rbRNA")), function(assay)
  lapply(setNames(c("counts", "data"), c("counts", "data")), function(slot)
    GetAssayData(states, assay = assay, slot = slot)[all_genes, , drop = FALSE]))
rm(states, m); invisible(gc())

save_pdf <- function(p, stem, width, height) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(stem, ".pdf"), p, width = width, height = height,
    device = cairo_pdf, bg = "white", limitsize = FALSE)
}

save_umap <- function(p, stem, width, height) {
  save_pdf(p, stem, width, height)
  ggsave(paste0(stem, ".png"), p, width = width, height = height,
    dpi = 180, bg = "white", limitsize = FALSE)
}

umap_panel <- function(level) {
  data <- cells
  set.seed(42); data <- data[sample.int(nrow(data)), ]
  data <- data[order(data[[level]] != "Mix", data[[level]] != "TEGLU Mix"), ]
  pal <- switch(level, label2 = colors_l2, label3 = colors_l3)
  centers <- do.call(rbind, lapply(unique(data[[level]]), function(label) {
    x <- data[data[[level]] == label, ]; mid <- c(median(x$UMAP_1), median(x$UMAP_2))
    j <- which.min((x$UMAP_1 - mid[1])^2 + (x$UMAP_2 - mid[2])^2)
    data.frame(UMAP_1 = x$UMAP_1[j], UMAP_2 = x$UMAP_2[j], label = label)
  }))
  ggplot(data, aes(UMAP_1, UMAP_2)) +
    geom_point(aes(color = .data[[level]]), size = .55, alpha = 1) +
    geom_label_repel(data = centers, aes(label = label), size = 3, seed = 42, max.overlaps = Inf,
      min.segment.length = 0, box.padding = .3, label.size = .15) +
    scale_color_manual(values = pal, breaks = names(pal), drop = FALSE) +
    coord_fixed(xlim = range(cells$UMAP_1), ylim = range(cells$UMAP_2)) + theme_classic(base_size = 11) +
    labs(x = "Original global UMAP 1", y = "Original global UMAP 2", color = NULL,
      subtitle = paste(nrow(data), "cells | Mix included | original coordinates")) +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
}
for (level in c("label2", "label3")) {
  p <- umap_panel(level) + ggtitle(paste("WNN", level, "| B4 + C1"))
  save_umap(p, file.path(out, "UMAP", paste0(level, "_global_UMAP_pooled")), ifelse(level == "label3", 18, 14), 12)
}

replicate_colors <- c(B4="#D73027",C1="#2166AC")
set.seed(42)
replicate_data <- cells;replicate_data<-replicate_data[sample.int(nrow(replicate_data)), ]
p <- ggplot(replicate_data,aes(UMAP_1,UMAP_2,color=replicate)) +
  ggrastr::rasterise(geom_point(size=.55,alpha=1),dpi=250) +
  scale_color_manual(values=replicate_colors)+coord_fixed(xlim=range(cells$UMAP_1),ylim=range(cells$UMAP_2))+
  theme_classic(base_size=11)+labs(title="WNN global UMAP | B4 + C1",color=NULL,
    x="Original global UMAP 1",y="Original global UMAP 2",subtitle="Mix included | original global coordinates")
save_umap(p,file.path(out,"UMAP/replicate_global_UMAP_pooled"),14,12)

keep <- cells$label2 != "Mix" & !cells$label3 %in% c("Mix", "TEGLU Mix")
mini <- CreateSeuratObject(counts = expr$totalRNA$counts[, keep, drop = FALSE], assay = "totalRNA")
mini <- SetAssayData(mini, assay = "totalRNA", slot = "data", new.data = expr$totalRNA$data[, keep, drop = FALSE])
mini[["rbRNA"]] <- CreateAssayObject(counts = expr$rbRNA$counts[, keep, drop = FALSE])
mini <- SetAssayData(mini, assay = "rbRNA", slot = "data", new.data = expr$rbRNA$data[, keep, drop = FALSE])
mini$subtype <- cells$label3[keep]
mini$major <- cells$label2[keep]
dot_order <- setdiff(subtype_order, c("Mix", "TEGLU Mix"))
dot_order_l2 <- setdiff(major_order, "Mix")

plot_dot <- function(dd, max_pct, title, is_te = FALSE) {
  ggplot(dd, aes(id, features.plot, color = avg.exp.scaled, size = pct.exp)) + geom_point(na.rm=TRUE) +
    geom_text(data=dd[is.na(dd$pct.exp),],aes(x=id,y=features.plot),label="NA",inherit.aes=FALSE,color="grey50",size=2.3)+theme_cowplot() +
    scale_color_gradientn(colors = c("blue", "white", "red"), limits = c(-2, 2), oob = scales::squish,
      name = ifelse(is_te, "TE\n(z-score)", "expression\n(z-score)")) +
    scale_size(range = c(0, 6), limits = c(0, max_pct), name = "% cells") +
    theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, size = 10),
      axis.text.y = element_text(face = "italic", size = 10)) + labs(x = NULL, y = NULL, title = title,
      subtitle = "Current manual labels | Mix and TEGLU Mix excluded | unmeasured genes shown as NA") +
    guides(color = guide_colorbar(order = 1), size = guide_legend(order = 2))
}

for (panel in c("label2", "label3")) {
  scope <- "pooled"
  o <- mini
  genes <- if(panel=="label2") markers_l2 else markers_l3
  group_labels <- if(panel=="label2") o$major else o$subtype
  levels_use <- intersect(if(panel=="label2") dot_order_l2 else dot_order, unique(group_labels))
  Idents(o) <- factor(group_labels, levels = levels_use)
  measured_genes <- intersect(genes, all_genes)
  dd <- lapply(c("totalRNA", "rbRNA"), function(assay) Seurat::DotPlot(o, assay = assay, features = intersect(genes,all_genes))$data)
  names(dd) <- c("totalRNA", "rbRNA")
  dd <- lapply(dd,function(v) {
    grid <- expand.grid(features.plot=genes,id=levels_use,stringsAsFactors=FALSE)
    v <- v[match(paste(grid$features.plot,grid$id),paste(v$features.plot,v$id)),]
    v$features.plot <- grid$features.plot;v$id <- grid$id;rownames(v)<-NULL;v
  })
  max_pct <- max(c(dd$totalRNA$pct.exp, dd$rbRNA$pct.exp),na.rm=TRUE)
  sums <- lapply(c("totalRNA","rbRNA"),function(assay) {
    values <- matrix(NA_real_,length(genes),length(levels_use),dimnames=list(genes,levels_use))
    values[measured_genes,] <- sapply(levels_use,function(label)
      Matrix::rowSums(GetAssayData(o,assay=assay,slot="counts")[measured_genes,group_labels==label,drop=FALSE]))
    values
  })
  te <- sums[[2]] / sums[[1]]; te[!is.finite(te)] <- NA_real_
  te_dd <- dd$totalRNA
  te_dd$avg.exp <- te[cbind(match(as.character(te_dd$features.plot), rownames(te)), match(as.character(te_dd$id), colnames(te)))]
  te_dd$avg.exp.scaled <- ave(te_dd$avg.exp, te_dd$features.plot, FUN = function(x) {
    z <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
    z[is.finite(x) & !is.finite(z)] <- 0; z
  })
  dd$TE <- te_dd
  folder <- file.path(out, "dotplot", scope); dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (assay in names(dd)) {
    v <- dd[[assay]]
    v$id <- factor(v$id, levels = levels_use); v$features.plot <- factor(v$features.plot, levels = genes)
    p <- plot_dot(v, max_pct, paste(panel, assay, scope, sep = " | "), assay == "TE")
    save_pdf(p, file.path(folder, paste0(panel, "_", assay)), max(10, length(levels_use) * .34 + 3),
      16)
  }
}
