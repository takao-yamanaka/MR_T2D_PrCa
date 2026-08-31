library(tidyverse)
library(vroom)
library(patchwork)
library(ggtext)

set.seed(0)

args <- commandArgs(trailingOnly = TRUE)
coloc_supported_only <- "--coloc-supported-only" %in% args

# ============================================
# File paths
# ============================================

sig_file   <- "MediationAnalysis_Proteome/MetaAnalysis/TwoStepMR_Results/TwoStepMR_NegativeMediationEffect_Proteins.tsv"
step1_file <- "MediationAnalysis_Proteome/MetaAnalysis/MetaAnalysis_Results/Step1MR_Results_by_Cohort.tsv"
step2_file <- "MediationAnalysis_Proteome/MetaAnalysis/MetaAnalysis_Results/Step2MR_Results_by_Cohort.tsv"
coloc_file <- "MediationAnalysis_Proteome/Colocalization/Results/ColocalizationAnalysis_SelectedMethod_Summary_All_Proteins.txt"

out_dir <- "MediationAnalysis_Proteome/MetaAnalysis/Figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

output_filename <- paste0(
  if (coloc_supported_only) {
    "TwoStepMR_ForestPlot_ColocalizationSupported"
  } else {
    "TwoStepMR_ForestPlot"
  },
  ".png"
)

# ============================================
# Figure text
# ============================================

fig_text <- list(
  panel_title      = "Proteome",
  step1_x          = "Beta (95% CI) for mediator\n(Step 1 MR: T2D -> mediator)",
  step2_x          = "OR (95% CI) for prostate cancer\n(Step 2 MR: mediator -> prostate cancer)",
  group_legend     = "Cohort",
  pval_fdr         = "FDR-adjusted\nP-value",
  only_suffix_html = " only)</span>"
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

get_pval_source_tbl <- function(df, sig_keys, key_cols, cohort_levels) {
  df %>%
    semi_join(sig_keys, by = key_cols) %>%
    filter(cohort %in% cohort_levels) %>%
    group_by(across(all_of(key_cols))) %>%
    summarise(
      has_meta = any(cohort == "Meta-analysis"),
      n_nonmeta = sum(cohort != "Meta-analysis"),
      source_label = case_when(
        has_meta ~ "Meta-analysis",
        n_nonmeta == 1 ~ as.character(cohort[cohort != "Meta-analysis"][1]),
        TRUE ~ NA_character_
      ),
      .groups = "drop"
    )
}

# ============================================
# Settings
# ============================================

key_cols <- c("gene", "SomaScanID", "SomaScan_protein", "olinkID", "olink_protein")

cohort_levels <- c("Fenland", "UKBPPP", "deCODE", "Meta-analysis")

cohort_colors <- c(
  "Fenland" = "#7C83FD",
  "UKBPPP" = "#18B7C9",
  "deCODE" = "#F26C63",
  "Meta-analysis" = "#2C3E63"
)

cohort_shapes <- c(
  "Fenland" = 17,
  "UKBPPP" = 18,
  "deCODE" = 15,
  "Meta-analysis" = 16
)

offset_map <- c(
  "Fenland" =  0.24,
  "UKBPPP" =   0.08,
  "deCODE" =  -0.08,
  "Meta-analysis" = -0.24
)

# Meta-analysis is slightly emphasized
linewidth_nonmeta <- 0.8
linewidth_meta    <- 1.5

pointsize_nonmeta <- 3.0
pointsize_meta    <- 4.5

coloc_support_threshold <- 0.8

# ============================================
# Read data
# ============================================

sig_tbl   <- vroom(sig_file, delim = "\t", show_col_types = FALSE)
step1_tbl <- vroom(step1_file, delim = "\t", show_col_types = FALSE)
step2_tbl <- vroom(step2_file, delim = "\t", show_col_types = FALSE)

if (coloc_supported_only) {
  coloc_supported_keys <- vroom(
    coloc_file,
    delim = "\t",
    show_col_types = FALSE
  ) %>%
    filter(
      if_any(
        ends_with("_PP.H4"),
        ~ !is.na(.x) & .x >= coloc_support_threshold
      )
    ) %>%
    select(all_of(key_cols)) %>%
    distinct()

  sig_tbl <- sig_tbl %>%
    semi_join(coloc_supported_keys, by = key_cols)

  if (nrow(sig_tbl) == 0) {
    stop(
      "No proteins met the colocalization support threshold (PP.H4 >= ",
      coloc_support_threshold,
      ")."
    )
  }

  message(
    "Colocalization-supported proteins (PP.H4 >= ",
    coloc_support_threshold,
    "): ",
    paste(sig_tbl$gene, collapse = ", ")
  )
}

# ============================================
# Prepare key and labels
# ============================================

sig_tbl <- sig_tbl %>%
  mutate(
    protein_label = gene,
    protein_label_display = paste0("<span style='font-size:20pt;'>", protein_label, "</span>")
  )

step1_tbl <- step1_tbl %>%
  mutate(protein_label = gene)

step2_tbl <- step2_tbl %>%
  mutate(protein_label = gene)

sig_keys <- sig_tbl %>%
  select(all_of(key_cols)) %>%
  distinct()

# Keep order from significant results table
protein_levels <- sig_tbl %>%
  distinct(protein_label) %>%
  pull(protein_label)

protein_levels_rev <- rev(protein_levels)

n_prot <- length(protein_levels_rev)

# Main plotting range and extended range for headers
ylim_use    <- c(0.5, n_prot + 0.5)
header_offset <- 0.95
pval_header_y <- n_prot + header_offset
ylim_header <- c(
  0.5,
  pval_header_y + if (coloc_supported_only) 0.08 else 0
)

# ============================================
# Prepare Step 1 plot data
# Step 1 MR: T2D -> Mediator
# ============================================

step1_plot <- step1_tbl %>%
  semi_join(sig_keys, by = key_cols) %>%
  filter(cohort %in% cohort_levels) %>%
  mutate(
    cohort = factor(cohort, levels = cohort_levels),
    protein_label = factor(protein_label, levels = protein_levels_rev),
    effect = beta_per_doubling,
    lci = beta_per_doubling - 1.96 * se_per_doubling,
    uci = beta_per_doubling + 1.96 * se_per_doubling,
    y_base = as.numeric(protein_label),
    y = y_base + offset_map[as.character(cohort)]
  )

# ============================================
# Prepare Step 2 plot data
# Step 2 MR: Mediator -> prostate cancer
# ============================================

step2_plot <- step2_tbl %>%
  semi_join(sig_keys, by = key_cols) %>%
  filter(cohort %in% cohort_levels) %>%
  mutate(
    cohort = factor(cohort, levels = cohort_levels),
    protein_label = factor(protein_label, levels = protein_levels_rev),
    effect = exp(beta),
    lci = exp(beta - 1.96 * se),
    uci = exp(beta + 1.96 * se),
    y_base = as.numeric(protein_label),
    y = y_base + offset_map[as.character(cohort)]
  )

# Split meta / non-meta
step1_nonmeta <- step1_plot %>%
  filter(cohort != "Meta-analysis")

step1_meta <- step1_plot %>%
  filter(cohort == "Meta-analysis")

step2_nonmeta <- step2_plot %>%
  filter(cohort != "Meta-analysis")

step2_meta <- step2_plot %>%
  filter(cohort == "Meta-analysis")

# ============================================
# FDR-adjusted p-value tables
# Use q-values from sig_file, but keep source labels such as "(UKBPPP only)"
# ============================================

step1_source_tbl <- get_pval_source_tbl(
  df = step1_tbl,
  sig_keys = sig_keys,
  key_cols = key_cols,
  cohort_levels = cohort_levels
)

step2_source_tbl <- get_pval_source_tbl(
  df = step2_tbl,
  sig_keys = sig_keys,
  key_cols = key_cols,
  cohort_levels = cohort_levels
)

step1_pvals <- sig_tbl %>%
  distinct(
    across(all_of(key_cols)),
    protein_label,
    Step1MR_meta_FDR_qval
  ) %>%
  left_join(step1_source_tbl, by = key_cols) %>%
  mutate(
    protein_label = factor(protein_label, levels = protein_levels_rev),
    y = as.numeric(protein_label),
    summary_pval = Step1MR_meta_FDR_qval,
    p_label = case_when(
      is.na(summary_pval) ~ "&mdash;",
      source_label == "Meta-analysis" ~ format_pval_html(summary_pval),
      !is.na(source_label) ~ paste0(
        format_pval_html(summary_pval),
        "<br><span style='font-size:13pt; color:#555555;'>(",
        source_label,
        fig_text$only_suffix_html
      ),
      TRUE ~ format_pval_html(summary_pval)
    )
  )

step2_pvals <- sig_tbl %>%
  distinct(
    across(all_of(key_cols)),
    protein_label,
    Step2MR_meta_FDR_qval
  ) %>%
  left_join(step2_source_tbl, by = key_cols) %>%
  mutate(
    protein_label = factor(protein_label, levels = protein_levels_rev),
    y = as.numeric(protein_label),
    summary_pval = Step2MR_meta_FDR_qval,
    p_label = case_when(
      is.na(summary_pval) ~ "&mdash;",
      source_label == "Meta-analysis" ~ format_pval_html(summary_pval),
      !is.na(source_label) ~ paste0(
        format_pval_html(summary_pval),
        "<br><span style='font-size:13pt; color:#555555;'>(",
        source_label,
        fig_text$only_suffix_html
      ),
      TRUE ~ format_pval_html(summary_pval)
    )
  )

# ============================================
# Alternating background rows
# ============================================

bg_df <- tibble(y = seq_len(n_prot)) %>%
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

label_df <- sig_tbl %>%
  distinct(protein_label, protein_label_display) %>%
  mutate(
    protein_label = factor(protein_label, levels = protein_levels_rev),
    y = as.numeric(protein_label)
  )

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
    aes(x = 0.05, label = protein_label_display),
    hjust = 0,
    size = 6.5,
    fill = NA,
    label.color = NA
  ) +
  scale_y_continuous(
    breaks = seq_len(n_prot),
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

  # non-meta cohorts
  geom_errorbarh(
    data = step1_nonmeta,
    aes(y = y, xmin = lci, xmax = uci, color = cohort),
    height = 0,
    linewidth = linewidth_nonmeta
  ) +
  geom_point(
    data = step1_nonmeta,
    aes(x = effect, y = y, color = cohort, shape = cohort),
    size = pointsize_nonmeta
  ) +

  # meta-analysis
  geom_errorbarh(
    data = step1_meta,
    aes(y = y, xmin = lci, xmax = uci, color = cohort),
    height = 0,
    linewidth = linewidth_meta
  ) +
  geom_point(
    data = step1_meta,
    aes(x = effect, y = y, color = cohort, shape = cohort),
    size = pointsize_meta
  ) +

  scale_color_manual(
    values = cohort_colors,
    drop = coloc_supported_only
  ) +
  scale_shape_manual(
    values = cohort_shapes,
    drop = coloc_supported_only
  ) +
  scale_y_continuous(
    breaks = seq_len(n_prot),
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
# Step 1 FDR-adjusted p-value column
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
    aes(x = 0, label = p_label),
    hjust = 0,
    size = 6.5,
    fill = NA,
    label.color = NA
  ) +
  annotate(
    "text",
    x = 0,
    y = pval_header_y,
    label = fig_text$pval_fdr,
    hjust = 0,
    fontface = "bold",
    size = 6.5
  ) +
  scale_y_continuous(
    breaks = seq_len(n_prot),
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

  # non-meta cohorts
  geom_errorbarh(
    data = step2_nonmeta,
    aes(y = y, xmin = lci, xmax = uci, color = cohort),
    height = 0,
    linewidth = linewidth_nonmeta
  ) +
  geom_point(
    data = step2_nonmeta,
    aes(x = effect, y = y, color = cohort, shape = cohort),
    size = pointsize_nonmeta
  ) +

  # meta-analysis
  geom_errorbarh(
    data = step2_meta,
    aes(y = y, xmin = lci, xmax = uci, color = cohort),
    height = 0,
    linewidth = linewidth_meta
  ) +
  geom_point(
    data = step2_meta,
    aes(x = effect, y = y, color = cohort, shape = cohort),
    size = pointsize_meta
  ) +

  scale_color_manual(
    values = cohort_colors,
    drop = coloc_supported_only
  ) +
  scale_shape_manual(
    values = cohort_shapes,
    drop = coloc_supported_only
  ) +
  scale_y_continuous(
    breaks = seq_len(n_prot),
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
# Step 2 FDR-adjusted p-value column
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
    aes(x = 0, label = p_label),
    hjust = 0,
    size = 6.5,
    fill = NA,
    label.color = NA
  ) +
  annotate(
    "text",
    x = 0,
    y = pval_header_y,
    label = fig_text$pval_fdr,
    hjust = 0,
    fontface = "bold",
    size = 6.5
  ) +
  scale_y_continuous(
    breaks = seq_len(n_prot),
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
    widths = c(2.8, 3.8, 1.7, 3.8, 1.7),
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
  height = if (coloc_supported_only) {
    1.05 * n_prot + 2.8
  } else {
    0.90 * n_prot + 2.2
  },
  dpi = 300
)
