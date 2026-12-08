suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

base_dir <- "."
input_rds <- file.path(base_dir, "01_data", "states_MLG123_with_ring.rds")
output_dir <- file.path(base_dir, "02_density")
factor_file <- file.path(output_dir, "density_area_factors_used.csv")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

replicate_levels <- c("replicate1", "replicate2")
type_levels <- c("4mWT", "4mAD", "8mWT", "8mAD", "14mWT", "14mAD")
label_levels <- c("MLG1", "MLG2", "MLG3")
fill_colors <- c(MLG1 = "#F8766D", MLG2 = "#00BA38", MLG3 = "#619CFF")

obj <- readRDS(input_rds)
stopifnot(inherits(obj, "Seurat"))
md <- obj@meta.data
stopifnot(all(c("replicate", "type", "label3") %in% colnames(md)))

area_factors <- read.csv(
  factor_file, check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot(all(c("replicate", "type", "factor") %in% colnames(area_factors)))
stopifnot(!anyDuplicated(area_factors[c("replicate", "type")]))

counts <- md |>
  transmute(
    replicate = as.character(.data$replicate),
    type = as.character(.data$type),
    label3 = as.character(.data$label3)
  ) |>
  filter(
    replicate %in% replicate_levels,
    type %in% type_levels,
    label3 %in% label_levels
  ) |>
  count(replicate, type, label3, name = "cell_count") |>
  complete(
    replicate = replicate_levels,
    type = type_levels,
    label3 = label_levels,
    fill = list(cell_count = 0L)
  )

density_rep <- counts |>
  left_join(area_factors, by = c("replicate", "type")) |>
  mutate(density = cell_count / factor)
stopifnot(!any(is.na(density_rep$factor)))

# Pool replicates by summing cell counts and sampled areas.
density_combined <- density_rep |>
  group_by(type, label3) |>
  summarise(
    replicate = "replicate1+replicate2",
    cell_count = sum(cell_count),
    factor = sum(factor),
    density = cell_count / factor,
    .groups = "drop"
  ) |>
  select(replicate, type, label3, cell_count, factor, density)

density_all <- bind_rows(density_rep, density_combined) |>
  mutate(
    replicate = factor(
      replicate,
      levels = c(replicate_levels, "replicate1+replicate2")
    ),
    type = factor(type, levels = type_levels),
    label3 = factor(label3, levels = label_levels)
  )

write.csv(
  density_rep,
  file.path(output_dir, "MLG_density_by_replicate.csv"),
  row.names = FALSE
)
write.csv(
  density_combined,
  file.path(output_dir, "MLG_density_replicates_combined.csv"),
  row.names = FALSE
)
write.csv(
  density_all |>
    mutate(across(c(replicate, type, label3), as.character)),
  file.path(output_dir, "MLG_density_all_plot_data.csv"),
  row.names = FALSE
)

base_plot <- function(df, title_text) {
  ggplot(df, aes(x = type, y = density, fill = label3)) +
    geom_col(width = 0.8) +
    scale_fill_manual(values = fill_colors, breaks = label_levels) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      legend.position = "right"
    ) +
    labs(title = title_text, x = "Type", y = "Density", fill = "State")
}

for (rep_value in replicate_levels) {
  df <- density_all |> filter(replicate == rep_value)
  p <- base_plot(df, rep_value)
  stem <- file.path(output_dir, paste0("MLG_density_", rep_value))
  ggsave(paste0(stem, ".pdf"), p, width = 7, height = 6)
  ggsave(paste0(stem, ".png"), p, width = 7, height = 6,
         dpi = 300, bg = "white")
}

df_two <- density_all |> filter(replicate %in% replicate_levels)
p_two <- base_plot(df_two, "") +
  facet_wrap(~replicate, nrow = 1, scales = "free_y") +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 15))
ggsave(
  file.path(output_dir, "MLG_density_replicates_side_by_side.pdf"),
  p_two, width = 14, height = 6
)
ggsave(
  file.path(output_dir, "MLG_density_replicates_side_by_side.png"),
  p_two, width = 14, height = 6, dpi = 300, bg = "white"
)

df_combined <- density_all |>
  filter(replicate == "replicate1+replicate2")
p_combined <- base_plot(df_combined, "replicate1 + replicate2")
ggsave(
  file.path(output_dir, "MLG_density_replicates_combined.pdf"),
  p_combined, width = 7, height = 6
)
ggsave(
  file.path(output_dir, "MLG_density_replicates_combined.png"),
  p_combined, width = 7, height = 6, dpi = 300, bg = "white"
)

write.csv(
  data.frame(
    metric = c(
      "MLG123_cells_used", "replicate1_cells", "replicate2_cells"
    ),
    value = c(
      sum(counts$cell_count),
      sum(counts$cell_count[counts$replicate == "replicate1"]),
      sum(counts$cell_count[counts$replicate == "replicate2"])
    )
  ),
  file.path(output_dir, "density_analysis_summary.csv"),
  row.names = FALSE
)

cat("Saved code and density results to:", output_dir, "\n")
print(density_combined)
