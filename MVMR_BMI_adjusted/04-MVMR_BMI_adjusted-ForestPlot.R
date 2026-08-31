library(tidyverse)
library(vroom)
library(patchwork)
library(grid)

# ----------------------------
# Settings
# ----------------------------
populations <- c("EUR", "EAS", "AFR", "AMR")

mr_dir <- "MR/Results/MR"
mvmr_results_dir <- "MVMR_BMI_adjusted/Results"
mvmr_results_file <- file.path(mvmr_results_dir, "MVMR_IVW_Results.txt")

# ----------------------------
# Helper: format p-values for plotmath
# ----------------------------
# 3 significant digits; keep trailing zeros for decimal notation
format_pval_plotmath <- function(pval) {
  out <- rep(NA_character_, length(pval))

  is_na <- is.na(pval)
  out[is_na] <- NA_character_

  p_non_na <- pval[!is_na]
  if (length(p_non_na) == 0) return(out)

  p3 <- signif(p_non_na, 3)
  sci <- formatC(p3, format = "e", digits = 2)

  formatted <- vapply(seq_along(sci), function(i) {
    parts <- strsplit(sci[i], "e")[[1]]
    coef <- parts[1]
    exp_val <- as.integer(parts[2])

    if (exp_val >= -2) {
      if (p3[i] == 0) {
        dec_str <- "0.000"
      } else {
        digits_after_decimal <- max(0, 3 - 1 - floor(log10(abs(p3[i]))))
        dec_str <- formatC(p3[i], format = "f", digits = digits_after_decimal)
      }
      paste0('"', dec_str, '"')
    } else {
      paste0(coef, " %*% 10^", exp_val)
    }
  }, character(1))

  out[!is_na] <- formatted
  out
}

# ----------------------------
# Helper: format OR / CI
# ----------------------------
# Fixed to 3 decimal places for visual consistency
format_or_fixed3 <- function(x) {
  out <- rep(NA_character_, length(x))
  is_na <- is.na(x)
  out[!is_na] <- formatC(x[!is_na], format = "f", digits = 3)
  out
}

# ----------------------------
# 1. Load UVMR results (T2D only)
# ----------------------------
mr_list <- lapply(populations, function(pop) {

  mr_file <- file.path(mr_dir, paste0(pop, "_T2D_PrCa_MR.txt"))

  vroom(mr_file, show_col_types = FALSE) %>%
    filter(
      exposure == "T2D",
      outcome == "PrCa",
      method == "Inverse variance weighted"
    ) %>%
    transmute(
      Population = pop,
      Method = "UVMR",
      Exposure = "T2D",
      beta = beta_per_doubling,
      se = se_per_doubling,
      OR = exp(beta_per_doubling),
      lower = exp(beta_per_doubling - 1.96 * se_per_doubling),
      upper = exp(beta_per_doubling + 1.96 * se_per_doubling),
      P_value = pval
    )
})

mr_df <- bind_rows(mr_list)

# ----------------------------
# 2. Load MVMR results (T2D and BMI)
# ----------------------------
mvmr_df <- vroom(mvmr_results_file, show_col_types = FALSE) %>%
  mutate(
    Population = str_trim(as.character(Population)),
    Exposure = str_trim(as.character(Exposure))
  ) %>%
  filter(Exposure %in% c("T2D", "BMI")) %>%
  mutate(
    Method = "MVMR",
    beta_plot = case_when(
      Exposure == "T2D" ~ beta_per_doubling,
      Exposure == "BMI" ~ beta
    ),
    se_plot = case_when(
      Exposure == "T2D" ~ se_per_doubling,
      Exposure == "BMI" ~ se
    ),
    OR_plot = case_when(
      Exposure == "T2D" ~ or_per_doubling,
      Exposure == "BMI" ~ or
    ),
    lower_plot = case_when(
      Exposure == "T2D" ~ or_lci95_per_doubling,
      Exposure == "BMI" ~ or_lci95
    ),
    upper_plot = case_when(
      Exposure == "T2D" ~ or_uci95_per_doubling,
      Exposure == "BMI" ~ or_uci95
    )
  ) %>%
  transmute(
    Population,
    Method,
    Exposure,
    beta = beta_plot,
    se = se_plot,
    OR = OR_plot,
    lower = lower_plot,
    upper = upper_plot,
    P_value = pval
  )

# ----------------------------
# 3. Combine and prepare plotting data
# ----------------------------
plot_df <- bind_rows(mr_df, mvmr_df) %>%
  mutate(
    Population = factor(Population, levels = populations),
    pop_label = recode(
      as.character(Population),
      EUR = "European",
      EAS = "East Asian",
      AFR = "African",
      AMR = "Admixed American"
    ),
    row_order = case_when(
      Method == "UVMR" & Exposure == "T2D" ~ 1,
      Method == "MVMR" & Exposure == "T2D" ~ 2,
      Method == "MVMR" & Exposure == "BMI" ~ 3
    )
  ) %>%
  filter(!is.na(row_order)) %>%
  arrange(Population, row_order) %>%
  mutate(
    or_ci_lab = paste0(
      format_or_fixed3(OR),
      " (", format_or_fixed3(lower),
      "-", format_or_fixed3(upper), ")"
    ),
    pval_lab = format_pval_plotmath(P_value),
    row_id = paste(Population, Method, Exposure, sep = "_")
  )

plot_df <- plot_df %>%
  group_by(Population) %>%
  mutate(
    pop_label_show = if_else(row_number() == 1, pop_label, ""),
    method_label_show = as.character(Method),
    exposure_label_show = as.character(Exposure)
  ) %>%
  ungroup()

# Header row
header_df <- tibble(
  Population = NA,
  Method = NA,
  Exposure = NA,
  beta = NA_real_,
  se = NA_real_,
  OR = NA_real_,
  lower = NA_real_,
  upper = NA_real_,
  P_value = NA_real_,
  pop_label = NA_character_,
  row_order = NA_real_,
  or_ci_lab = "OR (95% CI)",
  pval_lab = "bold(\"P-value\")",
  row_id = "_HEADER_",
  pop_label_show = "Ancestry",
  method_label_show = "Method",
  exposure_label_show = "Exposure"
)

df_plot <- bind_rows(plot_df, header_df) %>%
  mutate(
    y_axis_factor = factor(
      row_id,
      levels = rev(c("_HEADER_", plot_df$row_id))
    ),
    row_type = if_else(row_id == "_HEADER_", "header", "data")
  )

bold_flags <- ifelse(df_plot$row_type == "header", "bold", "plain")

# ----------------------------
# 4. Divider positions
# ----------------------------
y_levels <- levels(df_plot$y_axis_factor)

# (A) Divider between UVMR and MVMR within each ancestry
uvmr_rows <- plot_df %>%
  filter(Method == "UVMR", Exposure == "T2D") %>%
  pull(row_id)

short_divider_positions <- sapply(uvmr_rows, function(x) which(y_levels == x) - 0.5)
short_divider_positions <- short_divider_positions[short_divider_positions > 1]

short_divider_layer <- geom_hline(
  yintercept = short_divider_positions,
  linetype = "dashed",
  color = "grey70",
  linewidth = 0.35
)

# (B) Solid divider between ancestry groups
group_end_rows <- plot_df %>%
  group_by(Population) %>%
  summarise(last_row_id = dplyr::last(row_id), .groups = "drop")

group_divider_ids <- head(group_end_rows$last_row_id, -1)

group_divider_positions <- sapply(group_divider_ids, function(x) which(y_levels == x) - 0.5)
group_divider_positions <- group_divider_positions[group_divider_positions > 1]

group_divider_layer <- geom_hline(
  yintercept = group_divider_positions,
  linetype = "solid",
  color = "grey45",
  linewidth = 0.45
)

# (C) Thicker solid divider between header and European
header_divider_position <- which(y_levels == "_HEADER_") - 0.5

header_divider_layer <- geom_hline(
  yintercept = header_divider_position,
  linetype = "solid",
  color = "grey30",
  linewidth = 0.9
)

# ----------------------------
# 5. Build plot components
# ----------------------------

# Column 1: Ancestry
p_ancestry <- ggplot(df_plot, aes(y = y_axis_factor)) +
  header_divider_layer +
  group_divider_layer +
  geom_text(aes(x = 0, label = pop_label_show), hjust = 0, fontface = bold_flags) +
  theme_void() +
  coord_cartesian(xlim = c(0, 1.25), clip = "off") +
  theme(
    plot.margin = margin(0, 0, 0, 0)
  )

# Column 2: Method
p_method <- ggplot(df_plot, aes(y = y_axis_factor)) +
  header_divider_layer +
  group_divider_layer +
  short_divider_layer +
  geom_text(aes(x = 0, label = method_label_show), hjust = 0, fontface = bold_flags) +
  theme_void() +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  theme(plot.margin = margin(0, 0, 0, 0))

# Column 3: Exposure
p_exposure <- ggplot(df_plot, aes(y = y_axis_factor)) +
  header_divider_layer +
  group_divider_layer +
  short_divider_layer +
  geom_text(aes(x = 0, label = exposure_label_show), hjust = 0, fontface = bold_flags) +
  theme_void() +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  theme(plot.margin = margin(0, 0, 0, 0))

# Forest plot
df_data <- df_plot %>% filter(row_type == "data")

min_lim <- min(c(df_data$lower, 1), na.rm = TRUE)
max_lim <- max(c(df_data$upper, 1), na.rm = TRUE)
padding <- (max_lim - min_lim) * 0.15
xlim_forest <- c(min_lim - padding, max_lim + padding)

p_forest <- ggplot() +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  header_divider_layer +
  group_divider_layer +
  short_divider_layer +
  geom_linerange(
    data = df_data,
    aes(y = y_axis_factor, xmin = lower, xmax = upper),
    linewidth = 0.8
  ) +
  geom_point(
    data = df_data,
    aes(x = OR, y = y_axis_factor, shape = Method),
    size = 3,
    color = "navy"
  ) +
  scale_shape_manual(values = c(UVMR = 16, MVMR = 17)) +
  scale_y_discrete(drop = FALSE, limits = y_levels) +
  coord_cartesian(xlim = xlim_forest, clip = "off") +
  labs(
    x = "OR for prostate cancer (per doubling of odds in T2D liability or per 1-SD increase in BMI)",
    y = NULL
  ) +
  theme_classic() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0)
  )

# OR (95% CI) column
p_orci <- ggplot(df_plot, aes(y = y_axis_factor)) +
  header_divider_layer +
  group_divider_layer +
  short_divider_layer +
  geom_text(aes(x = 0, label = or_ci_lab), hjust = 0, fontface = bold_flags) +
  theme_void() +
  coord_cartesian(xlim = c(0, 2.1), clip = "off") +
  theme(plot.margin = margin(0, 0, 0, 0))

# P-value column
p_pval <- ggplot(df_plot, aes(y = y_axis_factor)) +
  header_divider_layer +
  group_divider_layer +
  short_divider_layer +
  geom_text(
    aes(x = 0, label = pval_lab),
    parse = TRUE, hjust = 0, fontface = bold_flags,
    na.rm = TRUE
  ) +
  theme_void() +
  coord_cartesian(xlim = c(0, 1.2), clip = "off") +
  theme(plot.margin = margin(0, 0, 0, 0))

# ----------------------------
# 6. Combine layout
# ----------------------------
layout_design <- c(
  area(t = 1, l = 1,  b = 40, r = 3),    # ancestry
  area(t = 1, l = 4,  b = 40, r = 5),    # method
  area(t = 1, l = 6,  b = 40, r = 7),    # exposure
  area(t = 1, l = 8,  b = 40, r = 13),   # forest
  area(t = 1, l = 14, b = 40, r = 16),   # OR (95% CI)
  area(t = 1, l = 17, b = 40, r = 19)    # P-value
)

forest_plot <- (p_ancestry + p_method + p_exposure + p_forest + p_orci + p_pval) +
  plot_layout(design = layout_design) &
  theme(
    plot.margin = margin(0, 0, 0, 0)
  )

print(forest_plot)

# ----------------------------
# 7. Save
# ----------------------------
ggsave(
  file.path(mvmr_results_dir, "T2D_BMI_UVMR_MVMR_ForestPlot.png"),
  plot = forest_plot,
  width = 11,
  height = 6,
  dpi = 300,
  bg = "white"
)