library(tidyverse)
library(patchwork)
library(grid)
library(vroom)
library(ggtext)

set.seed(0)

# =========================================================
# Function to Create a Meta-Analysis Forest Plot (IVW only)
# =========================================================
create_meta_forest_plot <- function(pop_data, meta_data,
                                    x_label = "OR for prostate cancer per doubling of genetic liability to T2D") {

  # Format OR / CI to fixed 3 decimal places
  format_or_fixed3 <- function(x) {
    out <- rep(NA_character_, length(x))
    is_na <- is.na(x)
    out[!is_na] <- formatC(x[!is_na], format = "f", digits = 3)
    out
  }

  # Format P-values for plotmath display (3 significant digits)
  # For decimal notation, return quoted strings so parse=TRUE keeps trailing zeros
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

  # Blank row between ancestry-specific results and meta-analysis
  blank_row <- tibble(
    row_id    = "_SPACE_",
    row_label = "",
    or        = NA_real_,
    or_lci95  = NA_real_,
    or_uci95  = NA_real_,
    pval      = NA_real_,
    or_ci_lab = "",
    pval_lab  = NA_character_,
    row_type  = "space"
  )

  # Meta-analysis row
  df_meta_raw <- meta_data %>%
    select(row_id, row_label, or, or_lci95, or_uci95, pval) %>%
    mutate(row_type = "meta")

  # Header row
  header_row <- tibble(
    row_id    = "_HEADER_",
    row_label = "Ancestry",
    or        = NA_real_,
    or_lci95  = NA_real_,
    or_uci95  = NA_real_,
    pval      = NA_real_,
    or_ci_lab = "OR (95% CI)",
    pval_lab  = "bold(\"P-value\")",
    row_type  = "header"
  )

  # Combine all rows
  df_plot <- bind_rows(
    pop_data %>% mutate(row_type = "population"),
    blank_row %>% select(row_id, row_label, or, or_lci95, or_uci95, pval, or_ci_lab, pval_lab, row_type),
    df_meta_raw
  ) %>%
    mutate(
      or_ci_lab = case_when(
        row_type %in% c("population", "meta") ~
          paste0(
            format_or_fixed3(or),
            " (",
            format_or_fixed3(or_lci95),
            "-",
            format_or_fixed3(or_uci95),
            ")"
          ),
        row_type == "space" ~ "",
        TRUE ~ NA_character_
      ),
      pval_lab = case_when(
        row_type %in% c("population", "meta") ~ format_pval_plotmath(pval),
        row_type == "space" ~ NA_character_,
        TRUE ~ NA_character_
      )
    ) %>%
    bind_rows(header_row, .) %>%
    mutate(
      y_axis_factor = factor(
        row_id,
        levels = rev(c("_HEADER_", pop_data$row_id, "_SPACE_", meta_data$row_id))
      )
    )

  # Bold face for header and meta rows
  bold_flags <- ifelse(df_plot$row_type %in% c("header", "meta"), "bold", "plain")

  # Position of the dashed divider (just above meta-analysis)
  y_levels   <- levels(df_plot$y_axis_factor)
  meta_y_num <- which(y_levels == meta_data$row_id[1])
  divider_y  <- meta_y_num + 0.5

  divider_layer <- geom_hline(
    yintercept = divider_y,
    linetype = "dashed", color = "grey70", linewidth = 0.35
  )

  # ---------- Component 1: Ancestry column (left) ----------
  p_left <- df_plot %>%
    ggplot(aes(y = y_axis_factor)) +
    divider_layer +
    geom_text(
      aes(x = 0, label = row_label),
      hjust = 0,
      fontface = bold_flags,
      lineheight = 0.85
    ) +
    theme_void() +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )


  # ---------- Component 2: Forest plot (middle) ----------
  df_pop  <- df_plot %>% filter(row_type == "population")
  df_meta <- df_plot %>% filter(row_type == "meta")

  min_lim <- min(c(df_pop$or_lci95, df_meta$or_lci95), 1, na.rm = TRUE)
  max_lim <- max(c(df_pop$or_uci95, df_meta$or_uci95), 1, na.rm = TRUE)
  padding <- (max_lim - min_lim) * 0.15
  xlim_forest <- c(min_lim - padding, max_lim + padding)

  diamond_df <- tibble(
    x = c(df_meta$or_lci95, df_meta$or, df_meta$or_uci95, df_meta$or),
    y = c(meta_y_num, meta_y_num + 0.3, meta_y_num, meta_y_num - 0.3)
  )

  p_mid <- ggplot() +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
    divider_layer +
    geom_linerange(
      data = df_pop,
      aes(y = y_axis_factor, xmin = or_lci95, xmax = or_uci95)
    ) +
    geom_point(
      data = df_pop,
      aes(x = or, y = y_axis_factor),
      shape = 16, size = 3, color = "navy"
    ) +
    geom_polygon(
      data = diamond_df,
      aes(x = x, y = y),
      fill = "darkred", color = "black", linewidth = 0.3
    ) +
    scale_y_discrete(drop = FALSE, limits = y_levels) +
    coord_cartesian(xlim = xlim_forest, clip = "off") +
    labs(x = x_label, y = NULL) +
    theme_classic() +
    theme(
      axis.line.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.title.y = element_blank(),
      plot.margin = margin(0, 0, 0, 0)
    )

  # ---------- Component 3: OR (95% CI) text ----------
  p_or_ci <- df_plot %>%
    ggplot(aes(y = y_axis_factor)) +
    divider_layer +
    geom_text(
      aes(x = 0, label = or_ci_lab),
      hjust = 0,
      fontface = bold_flags,
      na.rm = TRUE
    ) +
    theme_void() +
    coord_cartesian(xlim = c(0, 2.1), clip = "off") +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )

  # ---------- Component 4: P-value text ----------
  p_pval <- df_plot %>%
    ggplot(aes(y = y_axis_factor)) +
    divider_layer +
    geom_text(
      aes(x = 0, label = pval_lab),
      parse = TRUE,
      hjust = 0,
      fontface = bold_flags,
      na.rm = TRUE
    ) +
    theme_void() +
    coord_cartesian(xlim = c(0, 1.2), clip = "off") +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )

  # Layout
  layout_design <- c(
    area(t = 1, l = 1,  b = 30, r = 3),
    area(t = 1, l = 4,  b = 30, r = 8),
    area(t = 1, l = 9,  b = 30, r = 11),
    area(t = 1, l = 12, b = 30, r = 15)
  )

  p_left + p_mid + p_or_ci + p_pval +
    plot_layout(design = layout_design)
}

# =====================
# Load MR results
# =====================
results_dir       <- "MR_EAS_MetaSubtract/Results"
result_suffix     <- Sys.getenv("MR_RESULT_SUFFIX", unset = "")
pop_results_file  <- file.path(results_dir, paste0("MR_IVW_Results_Summary_EASMeta_minus_BBJ", result_suffix, ".tsv"))
meta_results_file <- file.path(results_dir, paste0("MR_IVW_MetaAnalysis_EASMeta_minus_BBJ", result_suffix, ".tsv"))

pop_all  <- vroom(pop_results_file, show_col_types = FALSE)
meta_all <- vroom(meta_results_file, show_col_types = FALSE)

# Population data (IVW only)
pop_data <- pop_all %>%
  filter(method == "IVW") %>%
  mutate(
    row_label = case_when(
      population == "EUR" ~ "European",
      population == "EAS" ~ "East Asian\n(disease-based\ncohort-subtracted)",
      population == "AFR" ~ "African",
      population == "AMR" ~ "Admixed American"
    )
  ) %>%
  transmute(
    row_id   = population,
    row_label,
    or       = or_per_doubling,
    or_lci95 = or_lci95_per_doubling,
    or_uci95 = or_uci95_per_doubling,
    pval     = pval
  ) %>%
  arrange(factor(row_id, levels = c("EUR", "EAS", "AFR", "AMR")))

# Meta-analysis data (IVW, random effects)
meta_data <- meta_all %>%
  filter(method == "IVW") %>%
  transmute(
    row_id    = "Meta",
    row_label = "Meta-analysis",
    or        = or_per_doubling_random,
    or_lci95  = or_lci95_per_doubling_random,
    or_uci95  = or_uci95_per_doubling_random,
    pval      = pval_random,
    Q_pval,
    I2
  )

if (nrow(pop_data) != 4) {
  stop("Expected IVW results for four ancestries.")
}

if (nrow(meta_data) != 1) {
  stop("Expected one IVW meta-analysis result.")
}

# =====================
# Build main plot
# =====================
plot_main <- create_meta_forest_plot(
  pop_data, meta_data,
  x_label = "OR for prostate cancer per doubling of genetic liability to T2D"
)

# =====================
# Heterogeneity caption
# =====================
format_q_pval_html <- function(p) {
  if (is.na(p)) return("")

  p3 <- signif(p, 3)
  sci <- formatC(p3, format = "e", digits = 2)
  parts <- strsplit(sci, "e")[[1]]
  coef <- parts[1]
  exp_val <- as.integer(parts[2])

  if (exp_val >= -2) {
    if (p3 == 0) {
      formatC(p3, format = "f", digits = 3)
    } else {
      digits_after_decimal <- max(0, 3 - 1 - floor(log10(abs(p3))))
      formatC(p3, format = "f", digits = digits_after_decimal)
    }
  } else {
    sprintf("%s × 10<sup>%d</sup>", coef, exp_val)
  }
}

I2_pct <- round(meta_data$I2 * 100, 1)
het_caption <- sprintf(
  "Between-ancestry heterogeneity: I² = %.1f%%, Cochran's Q p = %s",
  I2_pct, format_q_pval_html(meta_data$Q_pval)
)

# =====================
# Final plot
# =====================
plot_final <- plot_main +
  plot_annotation(
    caption = het_caption,
    theme = theme(
      plot.caption = ggtext::element_markdown(
        hjust = 0,
        size = 10,
        margin = margin(t = 8),
        colour = "grey30"
      )
    )
  ) &
  theme(
    plot.margin = margin(0, 0, 0, 0)
  )

# =====================
# Save
# =====================
plot_file <- file.path(
  results_dir,
  paste0("MR_ForestPlot_MetaAnalysis_IVW_EASMeta_minus_BBJ", result_suffix, ".png")
)

ggsave(
  plot_file,
  plot = plot_final,
  width = 10, height = 3.5, dpi = 300
)

message("Saved forest plot: ", plot_file)
