suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

base_dir <- "."
data_dir <- file.path(base_dir, "01_data")
output_dir <- file.path(base_dir, "02_ringdensity")
input_rds <- file.path(data_dir, "states_MLG123_with_ring.rds")
ring_input_dir <- file.path(data_dir, "ring_info_inputs")

replicate_levels <- c("replicate1", "replicate2")
analysis_levels <- c("replicate1", "replicate2", "replicate1+replicate2")
age_levels <- c("4mAD", "8mAD", "14mAD")
label_levels <- c("MLG1", "MLG2", "MLG3")
ring_levels <- c(
  "ring1_0_10um", "ring2_10_20um", "ring3_20_30um",
  "ring4_30_40um", "ring5_40_50um", "outer_50um_plus"
)
inner_rings <- ring_levels[1:5]
fill_colors <- c(MLG1 = "#F8766D", MLG2 = "#00BA38", MLG3 = "#619CFF")

obj <- readRDS(input_rds)
md <- obj@meta.data
required <- c(
  "replicate", "type", "label3", "ring_assignment",
  "assigned_plaque_id", "ring_info_available"
)
stopifnot(all(required %in% colnames(md)))

cells <- md |>
  transmute(
    cell_id = rownames(md),
    replicate = as.character(.data$replicate),
    type = as.character(.data$type),
    label3 = as.character(.data$label3),
    assigned_plaque_id = as.character(.data$assigned_plaque_id),
    ring = as.character(.data$ring_assignment),
    ring_info_available = as.logical(.data$ring_info_available)
  ) |>
  filter(
    replicate %in% replicate_levels,
    type %in% age_levels,
    label3 %in% label_levels,
    ring_info_available,
    ring %in% ring_levels
  )

read_area <- function(rep_value, age_value) {
  f <- file.path(
    ring_input_dir, rep_value, "plaque_area",
    paste0(age_value, "_plaque_ring_area_and_cells.csv")
  )
  stopifnot(file.exists(f))
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(all(c("plaque_id", "ring", "area_um2") %in% colnames(d)))
  d |>
    transmute(
      replicate = rep_value,
      type = age_value,
      assigned_plaque_id = as.character(.data$plaque_id),
      ring = as.character(.data$ring),
      area_um2 = as.numeric(.data$area_um2)
    ) |>
    filter(ring %in% ring_levels, is.finite(area_um2), area_um2 > 0) |>
    group_by(replicate, type, assigned_plaque_id, ring) |>
    summarise(area_um2 = sum(area_um2), .groups = "drop")
}

area_all <- bind_rows(lapply(replicate_levels, function(rep_value) {
  bind_rows(lapply(age_levels, function(age_value) {
    read_area(rep_value, age_value)
  }))
}))

unmatched <- cells |>
  distinct(replicate, type, assigned_plaque_id, ring) |>
  anti_join(
    area_all |>
      distinct(replicate, type, assigned_plaque_id, ring),
    by = c("replicate", "type", "assigned_plaque_id", "ring")
  )
write.csv(
  unmatched,
  file.path(output_dir, "significance_unmatched_cell_plaque_ring_keys.csv"),
  row.names = FALSE
)
stopifnot(nrow(unmatched) == 0L)

cell_counts <- cells |>
  count(
    replicate, type, assigned_plaque_id, ring, label3,
    name = "cell_count"
  )

# Complete every plaque-ring with all three subtypes, including zero counts.
per_plaque_rep <- area_all |>
  crossing(label3 = label_levels) |>
  left_join(
    cell_counts,
    by = c("replicate", "type", "assigned_plaque_id", "ring", "label3")
  ) |>
  mutate(
    cell_count = replace_na(cell_count, 0L),
    density_per_um2 = cell_count / area_um2,
    density_per_mm2 = density_per_um2 * 1e6,
    analysis_group = replicate
  )

per_plaque_combined <- per_plaque_rep |>
  mutate(analysis_group = "replicate1+replicate2")
per_plaque_all <- bind_rows(per_plaque_rep, per_plaque_combined)

pooled <- per_plaque_all |>
  group_by(analysis_group, type, ring, label3) |>
  summarise(
    plaque_n = n(),
    cell_count = sum(cell_count),
    total_area_um2 = sum(area_um2),
    density_per_um2 = cell_count / total_area_um2,
    density_per_mm2 = density_per_um2 * 1e6,
    .groups = "drop"
  )

outer_ref <- pooled |>
  filter(ring == "outer_50um_plus") |>
  transmute(
    analysis_group, type, label3,
    ref_density_per_mm2 = density_per_mm2
  )

safe_ttest_greater <- function(x, mu) {
  if (length(x) < 2L || !is.finite(mu)) {
    return(c(t_stat = NA_real_, p_value = NA_real_))
  }
  tryCatch({
    tt <- t.test(x, mu = mu, alternative = "greater")
    c(t_stat = unname(tt$statistic), p_value = tt$p.value)
  }, error = function(e) {
    if (all(is.finite(x)) && length(unique(x)) == 1L) {
      if (x[1] > mu) return(c(t_stat = Inf, p_value = 0))
      if (x[1] < mu) return(c(t_stat = -Inf, p_value = 1))
      return(c(t_stat = 0, p_value = 1))
    }
    c(t_stat = NA_real_, p_value = NA_real_)
  })
}

tests <- per_plaque_all |>
  filter(ring %in% inner_rings) |>
  group_by(analysis_group, type, ring, label3) |>
  summarise(
    n = n(),
    mean_density_per_mm2 = mean(density_per_mm2, na.rm = TRUE),
    density_values = list(density_per_mm2),
    .groups = "drop"
  ) |>
  left_join(
    outer_ref,
    by = c("analysis_group", "type", "label3")
  ) |>
  rowwise() |>
  mutate(
    test_result = list(safe_ttest_greater(
      unlist(density_values), ref_density_per_mm2
    )),
    t_stat = test_result[["t_stat"]],
    pval_oneside_gt = test_result[["p_value"]]
  ) |>
  ungroup() |>
  select(-density_values, -test_result) |>
  group_by(analysis_group, type) |>
  mutate(
    pval_adj = p.adjust(pval_oneside_gt, method = "BH"),
    pval_stars = case_when(
      pval_adj <= 0.0001 ~ "****",
      pval_adj <= 0.001 ~ "***",
      pval_adj <= 0.01 ~ "**",
      pval_adj <= 0.05 ~ "*",
      TRUE ~ ""
    )
  ) |>
  ungroup()

plot_df <- pooled |>
  left_join(
    tests |>
      select(analysis_group, type, ring, label3, pval_adj, pval_stars),
    by = c("analysis_group", "type", "ring", "label3")
  ) |>
  mutate(
    pval_stars = replace_na(pval_stars, ""),
    analysis_group = factor(analysis_group, levels = analysis_levels),
    type = factor(type, levels = age_levels),
    ring = factor(ring, levels = ring_levels),
    label3 = factor(label3, levels = label_levels)
  )

write.csv(
  per_plaque_all,
  file.path(output_dir, "MLG_density_per_plaque_for_significance.csv"),
  row.names = FALSE
)
write.csv(
  tests,
  file.path(output_dir, "MLG_ring_ttest_vs_outer_all_groups.csv"),
  row.names = FALSE
)
write.csv(
  plot_df |>
    mutate(across(c(analysis_group, type, ring, label3), as.character)),
  file.path(output_dir, "MLG_ring_density_plot_data_with_significance.csv"),
  row.names = FALSE
)

make_plot <- function(df, title_text) {
  ggplot(df, aes(x = ring, y = density_per_mm2, fill = label3)) +
    geom_col(width = 0.7) +
    geom_text(
      aes(label = pval_stars, group = label3),
      position = position_stack(vjust = 0.5),
      color = "black", fontface = "bold", size = 4,
      na.rm = TRUE
    ) +
    facet_wrap(~type, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = fill_colors, breaks = label_levels) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
    theme_classic(base_size = 13) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      strip.background = element_rect(fill = "white", color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      legend.position = "right"
    ) +
    labs(
      title = title_text,
      x = "Ring",
      y = expression("Cell density (per " * mm^2 * ")"),
      fill = "Cell state"
    )
}

plot_specs <- c(
  replicate1 = "replicate1",
  replicate2 = "replicate2",
  combined = "replicate1+replicate2"
)
for (tag in names(plot_specs)) {
  group_value <- unname(plot_specs[[tag]])
  df <- plot_df |> filter(analysis_group == group_value)
  p <- make_plot(df, if (tag == "combined") {
    "replicate1 + replicate2"
  } else group_value)
  stem <- file.path(
    output_dir, paste0("MLG_ring_density_", tag, "_with_significance")
  )
  ggsave(paste0(stem, ".pdf"), p, width = 15, height = 5)
  ggsave(paste0(stem, ".png"), p, width = 15, height = 5,
         dpi = 300, bg = "white")
}

df_two <- plot_df |> filter(analysis_group %in% replicate_levels)
p_two <- ggplot(
  df_two,
  aes(x = ring, y = density_per_mm2, fill = label3)
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = pval_stars, group = label3),
    position = position_stack(vjust = 0.5),
    color = "black", fontface = "bold", size = 3.5,
    na.rm = TRUE
  ) +
  facet_grid(analysis_group ~ type, scales = "free_y") +
  scale_fill_manual(values = fill_colors, breaks = label_levels) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "white", color = "black")
  ) +
  labs(
    x = "Ring", y = expression("Cell density (per " * mm^2 * ")"),
    fill = "Cell state"
  )
ggsave(
  file.path(output_dir, "MLG_ring_density_replicates_with_significance.pdf"),
  p_two, width = 16, height = 9
)
ggsave(
  file.path(output_dir, "MLG_ring_density_replicates_with_significance.png"),
  p_two, width = 16, height = 9, dpi = 300, bg = "white"
)

cat("Saved significance tests and annotated figures to:", output_dir, "\n")
cat("MLG1/2/3 AD cells used:", nrow(cells), "\n")
cat("Unmatched plaque-ring keys:", nrow(unmatched), "\n")
