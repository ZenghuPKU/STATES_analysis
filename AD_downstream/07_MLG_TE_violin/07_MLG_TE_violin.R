rm(list = ls())
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
})

code_dir <- Sys.getenv("WNN_CODE_DIR", "")
if (!nzchar(code_dir)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)

  code_dir <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
}
source(file.path(code_dir, "00_Runtime.R"))
input_rds <- public_rds
out_dir <- file.path(code_dir, "../07_MLG_TE_violin/results")
mlg_levels <- c("MLG1", "MLG2", "MLG3")
comparisons <- list(c("MLG1", "MLG2"), c("MLG2", "MLG3"), c("MLG1", "MLG3"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

states <- readRDS(input_rds)
states <- subset(states, cells = colnames(states)[states$states_nn_alg1_label3 %in% c("MLG1", "MLG2", "MLG3")])

total_sum <- Matrix::colSums(GetAssayData(states, assay = "totalRNA", slot = "counts"))
rb_sum <- Matrix::colSums(GetAssayData(states, assay = "rbRNA", slot = "counts"))

meta <- states@meta.data
te <- rb_sum / total_sum
all_cells <- data.frame(
  cell = colnames(states), label3 = as.character(meta$states_nn_alg1_label3),
  replicate = as.character(meta$replicate), type = as.character(meta$type),
  totalRNA_sum = as.numeric(total_sum), rbRNA_sum = as.numeric(rb_sum), TE = as.numeric(te)
)
keep <- all_cells$label3 %in% mlg_levels & is.finite(all_cells$TE) & all_cells$totalRNA_sum > 0
write.csv(all_cells[!keep, ], file.path(out_dir, "excluded_cells.csv"), row.names = FALSE)
df_mlg <- all_cells[keep, ]
df_mlg$label3 <- factor(df_mlg$label3, levels = mlg_levels)

write.csv(df_mlg, file.path(out_dir, "TE_per_cell_MLG123.csv"), row.names = FALSE)

run_welch_tests <- function(df) {
  tests <- lapply(comparisons, function(cc) {
    x <- df$TE[df$label3 == cc[1]]
    y <- df$TE[df$label3 == cc[2]]

    tt <- t.test(x, y, var.equal = FALSE)
    data.frame(group1 = cc[1], group2 = cc[2], n1 = length(x), n2 = length(y),
               mean1 = mean(x), mean2 = mean(y), mean_difference = mean(x) - mean(y),
               t_statistic = unname(tt$statistic), df = unname(tt$parameter),
               CI_low = tt$conf.int[1], CI_high = tt$conf.int[2], p.value = tt$p.value)
  })
  tests <- do.call(rbind, tests)
  tests$FDR <- p.adjust(tests$p.value, method = "BH")
  tests$FDR_signif <- as.character(cut(tests$FDR, breaks = c(-Inf, .0001, .001, .01, .05, Inf),
                                     labels = c("****", "***", "**", "*", "ns"), right = TRUE))
  tests
}

plot_te_violin <- function(df, tests, title) {
  span <- diff(range(df$TE))
  step <- max(span * .12, .02)
  annotations <- tests
  annotations$y.position <- max(df$TE) + seq_len(nrow(tests)) * step
  ggplot(df, aes(x = label3, y = TE, fill = label3)) +
    geom_violin(trim = FALSE, alpha = .7, color = NA) +
    geom_boxplot(width = .15, outlier.shape = NA, fill = "white", color = "black", alpha = .8) +
    scale_fill_brewer(palette = "Set2") +
    theme_classic() +
    labs(title = title, x = "MLG subtype (label3)",
         y = "TE = sum(rbRNA) / sum(totalRNA)", fill = "MLG") +
    ggpubr::stat_pvalue_manual(annotations, label = "FDR_signif", xmin = "group1", xmax = "group2",
                               y.position = "y.position", tip.length = .01, inherit.aes = FALSE) +
    labs(caption = "Welch's t-test; BH FDR across the three comparisons")
}

for (scope in c("pooled", "replicate0", "replicate1")) {
  df <- if (scope == "pooled") df_mlg else df_mlg[df_mlg$replicate == scope, ]
  target_dir <- if (scope == "pooled") out_dir else file.path(out_dir, "by_replicate", scope)
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  tests <- run_welch_tests(df)
  write.csv(tests, file.path(target_dir, "TE_Welch_MLG1-3_BH.csv"), row.names = FALSE)
  summary <- df %>% group_by(label3) %>%
    summarise(n_cells = n(), mean = mean(TE), sd = sd(TE), median = median(TE),
              q25 = quantile(TE, .25), q75 = quantile(TE, .75), .groups = "drop")
  write.csv(summary, file.path(target_dir, "TE_summary_MLG1-3.csv"), row.names = FALSE)
  title <- if (scope == "pooled") "TE per cell in MLG1-3" else paste0("TE per cell in MLG1-3: ", scope)
  p <- plot_te_violin(df, tests, title)
  ggsave(file.path(target_dir, "TE_violin_MLG1-3_box.pdf"), p, width = 5, height = 4)
  ggsave(file.path(target_dir, "TE_violin_MLG1-3_box.png"), p, width = 5, height = 4, dpi = 300)
}
write.csv(as.data.frame(table(label3 = df_mlg$label3, replicate = df_mlg$replicate, type = df_mlg$type)),
          file.path(out_dir, "cell_counts_by_subtype_replicate_type.csv"), row.names = FALSE)
writeLines(c(
  "TE per cell = sum(raw rbRNA counts across all assay features) / sum(raw totalRNA counts across all assay features).",
  "Input: released final annotation RDS; retain MLG1/2/3 with finite TE and positive totalRNA counts.",
  "Welch's two-sided t-test for MLG1 vs MLG2, MLG2 vs MLG3 and MLG1 vs MLG3; BH adjustment within each plot's three comparisons.",
  "Plot annotations are taken directly from exported BH FDR values, not recomputed by the plotting layer.",
  "Reference style: AD/16_violin_MLG/16_violin_MLG.R; violin without points, white boxplot and Set2 colors.",
  "Pooled and replicate-specific tests use cells as observations, following the AD script; these are not replicate-level tests."
), file.path(out_dir, "method_notes.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
writeLines("DONE: pooled and replicate-specific MLG TE violin plots.", file.path(out_dir, "completed.txt"))
