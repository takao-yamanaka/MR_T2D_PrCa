library(tidyverse)
library(vroom)
library(patchwork)
library(ggtext)

set.seed(0)

# ============================================
# File paths
# ============================================

analysis_dir <- "MediationAnalysis_CardioMetabolic/"
two_step_MR_results_dir <- paste0(analysis_dir, "TwoStepMR_Results/")
results_dir <- paste0(analysis_dir, "MR_Results_Summary/")

out_dir <- paste0(analysis_dir, "Figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

output_filename <- "TwoStepMR_ForestPlot.png"

# ============================================
# Figure text
# ============================================

fig_text <- list(
  panel_title  = "Cardio-metabolic traits",
  step1_x      = "Beta (95% CI) for mediator\n(Step 1 MR: T2D -> mediator)",
  step2_x      = "OR (95% CI) for prostate cancer\n(Step 2 MR: mediator -> prostate cancer)",
  group_legend = "Ancestry",
  pval_raw     = "P-value"
)

# ============================================
# Utility functions
# ============================================

format_pval_html <- function(p) {
  out <- rep("&mdash;", length(p))
  ok <- !is.na(p)

  if (any(ok)) {
    out[ok] <- vapply(p[ok], function(x) {
      p3 <- signif(x, 3)
      sci <- formatC(p3, format = "e", digits = 2)
      parts <- strsplit(sci, "e")[[1]]
      coef <- parts[1]
      exp_val <- as.integer(parts[2])

      if (exp_val >= -2) {
        if (p3 == 0) {
          "0.000"
        } else {
          digits_after_decimal <- max(0, 3 - 1 - floor(log10(abs(p3))))
          formatC(p3, format = "f", digits = digits_after_decimal)
        }
      } else {
        sprintf("%s × 10<sup>%d</sup>", coef, exp_val)
      }
    }, character(1))
  }

  out
}

# ============================================
# Settings
# ============================================

# Traits to display, top to bottom
target_traits <- c(
  "fasting_glucose_adj_BMI",
  "fasting_insulin_adj_BMI"
)

trait_display <- c(
  "fasting_glucose_adj_BMI" = "Fasting glucose",
  "fasting_insulin_adj_BMI" = "Fasting insulin"
)

population_levels <- c("EUR", "EAS", "AFR", "AMR")

population_colors <- c(
  "EUR" = "#7C83FD",
  "EAS" = "#18B7C9",
  "AFR" = "#F26C63",
  "AMR" = "#2C3E63"
)

population_shapes <- c(
  "EUR" = 17,
  "EAS" = 18,
  "AFR" = 15,
  "AMR" = 16
)

# Fixed vertical position per ancestry, so the same ancestry always
# sits on the same sub-row even when a trait is missing an ancestry
offset_map <- c(
  "EUR" =  0.30,
  "EAS" =  0.10,
  "AFR" = -0.10,
  "AMR" = -0.30
)

linewidth_estimate <- 1.0
pointsize_estimate <- 3.4

pval_text_size <- 4.6

# ============================================
# Read data
# ============================================

# Step 1 MR (T2D -> mediator): per-ancestry results incl. FDR q-values
step1_tbl <- map_dfr(
  population_levels,
  ~ vroom(
    paste0(two_step_MR_results_dir, .x, "_Step1MR_Results.tsv"),
    delim = "\t",
    show_col_types = FALSE
  )
)

# Step 2 MR (mediator -> prostate cancer): run for every mediator.
# FDR correction in the two-step pipeline is applied only to mediators
# passing Step 1, and none of the traits shown here passed, so the figure
# reports unadjusted p-values for both steps.
step2_tbl <- vroom(
  paste0(results_dir, "Step2MR_Results.tsv"),
  delim = "\t",
  show_col_types = FALSE
)

# ============================================
# Prepare labels and row order
# ============================================

trait_levels_rev <- rev(target_traits)

n_trait <- length(trait_levels_rev)

label_df <- tibble(trait = trait_levels_rev) %>%
  mutate(
    trait = factor(trait, levels = trait_levels_rev),
    y = as.numeric(trait),
    trait_label_display = paste0(
      "<span style='font-size:20pt;'>",
      trait_display[as.character(trait)],
      "</span>"
    )
  )

# Main plotting range and extended range for headers
header_offset <- 0.95
pval_header_y <- n_trait + header_offset
ylim_header <- c(0.5, pval_header_y)

# ============================================
# Prepare Step 1 plot data
# Step 1 MR: T2D -> mediator (beta per doubling of T2D odds)
# ============================================

step1_plot <- step1_tbl %>%
  filter(trait %in% target_traits, population %in% population_levels) %>%
  filter(!is.na(Step1MR_beta_per_doubling)) %>%
  mutate(
    population = factor(population, levels = population_levels),
    trait = factor(trait, levels = trait_levels_rev),
    effect = Step1MR_beta_per_doubling,
    lci = Step1MR_beta_per_doubling - 1.96 * Step1MR_se_per_doubling,
    uci = Step1MR_beta_per_doubling + 1.96 * Step1MR_se_per_doubling,
    y_base = as.numeric(trait),
    y = y_base + offset_map[as.character(population)]
  )

# ============================================
# Prepare Step 2 plot data
# Step 2 MR: mediator -> prostate cancer (OR)
# ============================================

step2_plot <- step2_tbl %>%
  filter(trait %in% target_traits, population %in% population_levels) %>%
  mutate(
    beta = coalesce(IVW_beta, Wald_ratio_beta),
    se = coalesce(IVW_se, Wald_ratio_se),
    pval = coalesce(IVW_pval, Wald_ratio_pval)
  ) %>%
  filter(!is.na(beta)) %>%
  mutate(
    population = factor(population, levels = population_levels),
    trait = factor(trait, levels = trait_levels_rev),
    effect = exp(beta),
    lci = exp(beta - 1.96 * se),
    uci = exp(beta + 1.96 * se),
    y_base = as.numeric(trait),
    y = y_base + offset_map[as.character(population)]
  )

# ============================================
# P-value tables
# Unadjusted p-values for both steps, so the two columns match
# ============================================

step1_pvals <- step1_plot %>%
  transmute(
    population,
    trait,
    y,
    p_label = format_pval_html(Step1MR_pval)
  )

step2_pvals <- step2_plot %>%
  transmute(
    population,
    trait,
    y,
    p_label = format_pval_html(pval)
  )

# ============================================
# Alternating background rows
# ============================================

bg_df <- tibble(y = seq_len(n_trait)) %>%
  filter(y %% 2 == 0)

# ============================================
# Axis limits
# ============================================

step1_xlim <- range(c(step1_plot$lci, step1_plot$uci, 0), na.rm = TRUE)
step1_pad  <- diff(step1_xlim) * 0.08
step1_xlim <- c(step1_xlim[1] - step1_pad, step1_xlim[2] + step1_pad)

step2_xlim <- range(c(step2_plot$lci, step2_plot$uci, 1), na.rm = TRUE)
step2_pad  <- diff(step2_xlim) * 0.08
step2_xlim <- c(step2_xlim[1] - step2_pad, step2_xlim[2] + step2_pad)

# ============================================
# Common theme
# ============================================

base_theme <- theme_minimal(base_size = 15) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(linetype = "dotted", color = "grey70"),
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 16),
    plot.margin = margin(5, 5, 5, 5)
  )

# ============================================
# Left labels
# ============================================

p_labels <- ggplot(label_df, aes(y = y)) +
  labs(title = fig_text$panel_title) +
  geom_rect(
    data = bg_df,
    aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
    inherit.aes = FALSE,
    fill = "grey90",
    color = NA
  ) +
  ggtext::geom_richtext(
    aes(x = 0.05, label = trait_label_display),
    hjust = 0,
    size = 6.5,
    fill = NA,
    label.color = NA
  ) +
  scale_y_continuous(
    breaks = seq_len(n_trait),
    limits = ylim_header,
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = c(0, 1),
    ylim = ylim_header,
    clip = "off"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(
      size = 22,
      face = "bold",
      hjust = 0,
      margin = margin(b = 8)
    ),
    plot.margin = margin(28, 4, 42, 4)
  )

# ============================================
# Step 1 forest plot
# ============================================

p_step1 <- ggplot() +
  geom_rect(
    data = bg_df,
    aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
    inherit.aes = FALSE,
    fill = "grey90",
    color = NA
  ) +
  geom_vline(
    xintercept = 0,
    color = "grey35",
    linewidth = 0.8
  ) +
  geom_errorbarh(
    data = step1_plot,
    aes(y = y, xmin = lci, xmax = uci, color = population),
    height = 0,
    linewidth = linewidth_estimate
  ) +
  geom_point(
    data = step1_plot,
    aes(x = effect, y = y, color = population, shape = population),
    size = pointsize_estimate
  ) +
  scale_color_manual(
    values = population_colors,
    drop = FALSE
  ) +
  scale_shape_manual(
    values = population_shapes,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq_len(n_trait),
    labels = NULL,
    limits = ylim_header,
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = step1_xlim,
    ylim = ylim_header,
    clip = "off"
  ) +
  labs(
    x = fig_text$step1_x,
    color = fig_text$group_legend,
    shape = fig_text$group_legend
  ) +
  base_theme +
  theme(
    axis.text.y = element_blank()
  )

# ============================================
# Step 1 p-value column
# ============================================

p_step1_p <- ggplot(step1_pvals, aes(y = y)) +
  geom_rect(
    data = bg_df,
    aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
    inherit.aes = FALSE,
    fill = "grey90",
    color = NA
  ) +
  ggtext::geom_richtext(
    aes(x = 0, label = p_label, color = population),
    hjust = 0,
    size = pval_text_size,
    fill = NA,
    label.color = NA,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = 0,
    y = pval_header_y,
    label = fig_text$pval_raw,
    hjust = 0,
    fontface = "bold",
    size = 6.0
  ) +
  scale_color_manual(values = population_colors, drop = FALSE) +
  scale_y_continuous(
    breaks = seq_len(n_trait),
    limits = ylim_header,
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = c(0, 2.1),
    ylim = ylim_header,
    clip = "off"
  ) +
  theme_void() +
  theme(
    plot.margin = margin(28, 5, 42, 5)
  )

# ============================================
# Step 2 forest plot
# ============================================

p_step2 <- ggplot() +
  geom_rect(
    data = bg_df,
    aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
    inherit.aes = FALSE,
    fill = "grey90",
    color = NA
  ) +
  geom_vline(
    xintercept = 1,
    color = "grey35",
    linewidth = 0.8
  ) +
  geom_errorbarh(
    data = step2_plot,
    aes(y = y, xmin = lci, xmax = uci, color = population),
    height = 0,
    linewidth = linewidth_estimate
  ) +
  geom_point(
    data = step2_plot,
    aes(x = effect, y = y, color = population, shape = population),
    size = pointsize_estimate
  ) +
  scale_color_manual(
    values = population_colors,
    drop = FALSE
  ) +
  scale_shape_manual(
    values = population_shapes,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq_len(n_trait),
    labels = NULL,
    limits = ylim_header,
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = step2_xlim,
    ylim = ylim_header,
    clip = "off"
  ) +
  labs(
    x = fig_text$step2_x,
    color = fig_text$group_legend,
    shape = fig_text$group_legend
  ) +
  base_theme +
  theme(
    axis.text.y = element_blank()
  )

# ============================================
# Step 2 p-value column
# ============================================

p_step2_p <- ggplot(step2_pvals, aes(y = y)) +
  geom_rect(
    data = bg_df,
    aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
    inherit.aes = FALSE,
    fill = "grey90",
    color = NA
  ) +
  ggtext::geom_richtext(
    aes(x = 0, label = p_label, color = population),
    hjust = 0,
    size = pval_text_size,
    fill = NA,
    label.color = NA,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = 0,
    y = pval_header_y,
    label = fig_text$pval_raw,
    hjust = 0,
    fontface = "bold",
    size = 6.0
  ) +
  scale_color_manual(values = population_colors, drop = FALSE) +
  scale_y_continuous(
    breaks = seq_len(n_trait),
    limits = ylim_header,
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = c(0, 2.1),
    ylim = ylim_header,
    clip = "off"
  ) +
  theme_void() +
  theme(
    plot.margin = margin(28, 5, 42, 5)
  )

# ============================================
# Combine plots
# ============================================

final_plot <- p_labels + p_step1 + p_step1_p + p_step2 + p_step2_p +
  plot_layout(
    widths = c(2.6, 4.2, 1.5, 4.2, 1.5),
    guides = "collect"
  ) &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.box.just = "center",
    legend.title = element_text(size = 17),
    legend.text = element_text(size = 16)
  )

# ============================================
# Save figure
# ============================================

ggsave(
  filename = file.path(out_dir, output_filename),
  plot = final_plot,
  width = 18,
  height = 2.0 * n_trait + 3.0,
  dpi = 300
)
