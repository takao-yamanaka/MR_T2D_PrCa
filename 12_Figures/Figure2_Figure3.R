# =========================================================
# Figure 2. MR of genetic liability to T2D on PrCa by ancestry, with the random-effects meta-analysis
# Figure 3. Univariable and multivariable (BMI-adjusted) MR by ancestry
# Inputs: 01_MR/Results/MR_Results_Summary.tsv, 01_MR/Results/MR_MetaAnalysis.tsv, 02_MVMR_BMI/Results/MVMR_IVW_Results.txt
# Output: Figures/Figure2.png/.pdf, Figures/Figure3.png/.pdf
# Fonts: Noto Sans CJK JP (plain, bold) and Liberation Sans (italics)
# =========================================================

if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("ja_JP.UTF-8", "C.UTF-8", "en_US.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(vroom)
  library(patchwork)
  library(ggtext)
  library(ragg)
})

# =========================================================
# Fonts
# =========================================================
base_font   <- "Noto Sans CJK JP"
italic_font <- "NotoCJKItalicLatin"   # Noto CJK plain/bold + Liberation Sans italic, for an italic "P"
systemfonts::register_font(
  name       = italic_font,
  plain      = systemfonts::match_fonts(base_font)$path,
  bold       = systemfonts::match_fonts(base_font, weight = "bold")$path,
  italic     = systemfonts::match_fonts("Liberation Sans", italic = TRUE)$path,
  bolditalic = systemfonts::match_fonts("Liberation Sans", italic = TRUE, weight = "bold")$path
)
it <- function(x) sprintf("<span style='font-family:%s'>*%s*</span>", italic_font, x)

dir.create("Figures", showWarnings = FALSE)

# =========================================================
# Style
# =========================================================
fig_w     <- 7.2
fs_body   <- 8.5
fs_head   <- 8.5
fs_tick   <- 7.5
fs_axis   <- 8.5
fs_dir    <- 8
fs_note   <- 7.5
pt        <- ggplot2::.pt
row_h     <- 0.27     # inches per row
col_t2d   <- "#1F3A68"
col_bmi   <- "grey50"
col_meta  <- "#8B0000"
shade_col <- "grey95"
rule_col  <- "grey25"

theme_cell <- theme_void(base_family = base_font) +
  theme(plot.margin = margin(0, 0, 0, 0), axis.ticks.length = unit(0, "pt"))

text_w <- function(x, size, bold = FALSE) {
  x <- gsub("<[^>]+>", "", x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(0)
  max(textshaping::shape_text(x, family = base_font, size = size, res = 72,
                              weight = if (bold) "bold" else "normal")$metrics$width) / 72
}

fmt3 <- function(x) formatC(x, format = "f", digits = 3)
format_p <- function(p) {
  vapply(p, function(x) {
    p3 <- signif(x, 3)
    parts <- strsplit(formatC(p3, format = "e", digits = 2), "e")[[1]]
    e <- as.integer(parts[2])
    if (e >= -2) formatC(p3, format = "f", digits = max(0, 3 - 1 - floor(log10(abs(p3)))))
    else sprintf("%s × 10<sup>−%d</sup>", parts[1], -e)
  }, character(1))
}

or_breaks <- function(lim) {
  cand <- if (lim[2] / lim[1] > 1.8) c(0.5, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 2) else c(0.7, 0.8, 0.9, 1, 1.1, 1.2)
  cand[cand >= lim[1] & cand <= lim[2]]
}

# =========================================================
# Generic table + forest figure
#   rows: one row per estimate with y, est, lci, uci, shape, colour, bold, and the text fields named in `cols`
#   groups: optional tibble(y0, y1, label, shade) for labels spanning several rows (ancestry)
# =========================================================
forest_figure <- function(rows, groups, cols, L, out, note = NULL, meta_gap_y = NULL) {
  y_head <- max(rows$y) + 1
  y_lim  <- c(min(rows$y) - 0.5, y_head + 0.55)   # bottom = bottom rule = forest x-axis line
  ys     <- scale_y_continuous(limits = y_lim, expand = c(0, 0))
  shades <- if (is.null(groups)) tibble(y0 = numeric(0), y1 = numeric(0)) else filter(groups, shade)

  rules <- list(
    geom_hline(yintercept = y_head - 0.5, colour = rule_col, linewidth = 0.45),
    geom_hline(yintercept = min(rows$y) - 0.5, colour = rule_col, linewidth = 0.45)
  )
  if (!is.null(meta_gap_y)) rules <- c(rules, list(
    geom_hline(yintercept = meta_gap_y, colour = "grey60", linewidth = 0.3, linetype = "dashed")))
  shade_layer <- function(xmin, xmax) {
    geom_rect(data = shades, aes(xmin = xmin, xmax = xmax, ymin = y0 - 0.5, ymax = y1 + 0.5),
              inherit.aes = FALSE, fill = shade_col, colour = NA)
  }
  header <- function(lab, x, hjust) {
    annotate("richtext", x = x, y = y_head, label = lab, hjust = hjust, size = fs_head / pt,
             family = base_font, fontface = "bold", fill = NA, label.colour = NA, label.padding = unit(0, "pt"))
  }

  # --- text columns (left of the forest) ---
  pad <- 0.06   # inches of padding at the left of each text column
  text_col <- function(cl, w) {
    x0 <- pad / w
    g <- ggplot() + shade_layer(-Inf, Inf) + rules + header(cl$head, x0, 0)
    if (identical(cl$field, ".group")) {
      g <- g + geom_richtext(data = groups, aes(x = x0, y = (y0 + y1) / 2, label = label), hjust = 0,
                             size = fs_body / pt, family = base_font, fill = NA, label.colour = NA,
                             label.padding = unit(0, "pt"))
    } else {
      d <- rows %>% mutate(lab = .data[[cl$field]],
                           lab = if_else(bold, paste0("**", lab, "**"), lab))
      g <- g + geom_richtext(data = d, aes(x = x0, y = y, label = lab), hjust = 0, size = fs_body / pt,
                             family = base_font, fill = NA, label.colour = NA, label.padding = unit(0, "pt"))
    }
    g + ys + coord_cartesian(xlim = c(0, 1), clip = "off") + theme_cell
  }

  # --- forest ---
  lim <- exp(range(log(c(rows$lci, rows$uci, 1))) + c(-1, 1) * 0.06 * diff(range(log(c(rows$lci, rows$uci, 1)))))
  pts  <- filter(rows, shape != "diamond")
  dia  <- filter(rows, shape == "diamond")
  dia_poly <- dia %>% rowwise() %>%
    reframe(id = y, x = c(lci, est, uci, est), y = c(y, y + 0.3, y, y - 0.3))
  # shading limited to the panel (clip is off, so anything wider would paint over the text columns)
  p_forest <- ggplot() +
    shade_layer(lim[1], lim[2]) + rules +
    annotate("segment", x = 1, xend = 1, y = min(rows$y) - 0.5, yend = y_head - 0.5,
             colour = "grey45", linewidth = 0.4, linetype = "dashed") +
    geom_linerange(data = pts, aes(y = y, xmin = lci, xmax = uci, colour = colour), linewidth = 0.6) +
    geom_point(data = pts, aes(x = est, y = y, colour = colour, shape = shape), size = 2.1, fill = "white") +
    geom_polygon(data = dia_poly, aes(x = x, y = y, group = id), fill = col_meta, colour = col_meta) +
    scale_colour_identity() +
    scale_shape_manual(values = c(circle = 16, triangle = 17), guide = "none") +
    scale_x_log10(breaks = or_breaks(lim), labels = function(b) formatC(b, format = "f", digits = 1)) +
    ys + coord_cartesian(xlim = lim, expand = FALSE, clip = "off") +
    theme_minimal(base_family = base_font, base_size = fs_tick) +
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.length.y = unit(0, "pt"),
      axis.text.x = element_text(size = fs_tick, colour = "grey15"),
      axis.ticks.x = element_line(colour = "grey25", linewidth = 0.35),
      axis.ticks.length.x = unit(2.5, "pt"),
      axis.line.x = element_line(colour = "grey25", linewidth = 0.35),
      plot.margin = margin(0, 0, 0, 0)
    )

  # --- OR and P columns ---
  or_col <- function(w) {
    x0 <- pad / w
    d <- rows %>% mutate(lab = sprintf("%s (%s–%s)", fmt3(est), fmt3(lci), fmt3(uci)),
                         lab = if_else(bold, paste0("**", lab, "**"), lab))
    ggplot() + shade_layer(-Inf, Inf) + rules + header(L$h_or, x0, 0) +
      geom_richtext(data = d, aes(x = x0, y = y, label = lab), hjust = 0, size = fs_body / pt,
                    family = base_font, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      ys + coord_cartesian(xlim = c(0, 1), clip = "off") + theme_cell
  }
  p_col <- function(w) {
    x0 <- pad / w
    d <- rows %>% mutate(lab = format_p(p))
    ggplot() + shade_layer(-Inf, Inf) + rules + header(L$h_p, x0, 0) +
      geom_richtext(data = d, aes(x = x0, y = y, label = lab), hjust = 0, size = fs_body / pt,
                    family = base_font, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      ys + coord_cartesian(xlim = c(0, 1), clip = "off") + theme_cell
  }

  # --- widths from the measured text ---
  w_text <- vapply(cols, function(cl) {
    vals <- if (identical(cl$field, ".group")) groups$label else rows[[cl$field]]
    max(text_w(cl$head, fs_head, TRUE), text_w(vals, fs_body, any(rows$bold))) + pad + 0.18
  }, numeric(1))
  or_txt <- sprintf("%s (%s–%s)", fmt3(rows$est), fmt3(rows$lci), fmt3(rows$uci))
  w_or <- max(text_w(L$h_or, fs_head, TRUE), text_w(or_txt, fs_body, TRUE)) + pad + 0.15
  w_p  <- max(text_w(L$h_p, fs_head, TRUE), text_w(format_p(rows$p), fs_body)) + pad + 0.05
  w_forest <- fig_w - 0.12 - sum(w_text) - w_or - w_p
  if (w_forest < 2) warning(out, ": forest column only ", round(w_forest, 2), " in")

  # --- direction row + axis title under the forest ---
  u_per_in <- diff(log10(lim)) / w_forest
  d0  <- 0.08 * u_per_in
  len <- (max(text_w(c(L$dir_low, L$dir_high), fs_dir)) + 0.12) * u_per_in
  dir_df <- tibble(x0 = 10^c(-d0, d0), x1 = 10^c(-d0 - len, d0 + len), lab = c(L$dir_low, L$dir_high))
  p_dir <- ggplot(dir_df) +
    geom_segment(aes(x = x0, xend = x1, y = 0.25, yend = 0.25), linewidth = 0.55, colour = "grey20",
                 arrow = arrow(length = unit(0.06, "in"), angle = 25, type = "closed")) +
    geom_text(aes(x = sqrt(x0 * x1), y = 0.72, label = lab), size = fs_dir / pt, family = base_font,
              colour = "grey10") +
    scale_x_log10() + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    coord_cartesian(xlim = lim, expand = FALSE, clip = "off") + labs(x = L$x_title) +
    theme_void(base_family = base_font) +
    theme(axis.title.x = element_text(size = fs_axis, family = base_font, margin = margin(t = 5)),
          plot.margin = margin(0, 0, 0, 0))

  # --- assemble ---
  plots <- c(Map(text_col, cols, w_text), list(p_forest, or_col(w_or), p_col(w_p)))
  n <- length(plots)
  fc <- length(cols) + 1
  design <- c(lapply(seq_len(n), function(i) area(1, i)), list(area(2, fc)))
  plots <- c(plots, list(p_dir))
  heights_in <- c(row_h * diff(y_lim), 0.36)
  if (!is.null(note)) {
    p_note <- ggplot() +
      annotate("richtext", x = 0, y = 0.5, label = note, hjust = 0, size = fs_note / pt, family = base_font,
               fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_cell
    plots <- c(plots, list(p_note))
    design <- c(design, list(area(3, 1, 3, n)))
    heights_in <- c(heights_in, 0.30)
  }
  design <- do.call(c, design)
  fig <- wrap_plots(plots) +
    plot_layout(design = design, widths = c(w_text, w_forest, w_or, w_p), heights = heights_in) &
    theme(plot.background = element_rect(fill = "white", colour = NA))

  # height: table + tick labels (~0.17 in) + direction row + axis title (~0.22 in) + note + margins
  fig_h <- sum(heights_in) + 0.17 + 0.22 + 0.10
  ggsave(out, fig, width = fig_w, height = fig_h, dpi = 600, device = ragg::agg_png, bg = "white")
  ggsave(sub("\\.png$", ".pdf", out), fig, width = fig_w, height = fig_h, device = cairo_pdf, bg = "white")
  cat(sprintf("Saved: %s (+ .pdf, %.2f x %.2f in)\n", out, fig_w, fig_h))
}

# =========================================================
# Data
# =========================================================
anc_order <- c("EUR", "EAS", "AFR", "AMR")
labels <- list(
  EN = list(anc = c(EUR = "European", EAS = "East Asian", AFR = "African", AMR = "Admixed American"),
            meta = "Meta-analysis", h_anc = "Ancestry", h_method = "Analysis", h_exp = "Exposure",
            h_or = "OR (95% CI)", h_p = it("P"),
            uvmr = "UVMR", mvmr = "MVMR",
            uvmr_t2d = "UVMR", mvmr_t2d = "MVMR (BMI-adjusted)",
            t2d = "T2D", bmi = "BMI",
            dir_low = "Lower risk of prostate cancer", dir_high = "Higher risk of prostate cancer",
            x_mr = "OR for prostate cancer per doubling of the genetically predicted odds of T2D",
            x_mvmr_t2d = "OR for prostate cancer per doubling of the genetically predicted odds of T2D",
            x_mvmr_bmi = "OR for prostate cancer per doubling of the odds of T2D or per 1-SD increase in BMI")
)

mr_sum  <- vroom("01_MR/Results/MR_Results_Summary.tsv", show_col_types = FALSE)
mr_meta <- vroom("01_MR/Results/MR_MetaAnalysis.tsv", show_col_types = FALSE) %>% rename(method = 1)
mvmr    <- vroom("02_MVMR_BMI/Results/MVMR_IVW_Results.txt", show_col_types = FALSE)

uvmr <- mr_sum %>% filter(method == "IVW") %>%
  transmute(pop = population, est = or_per_doubling, lci = or_lci95_per_doubling,
            uci = or_uci95_per_doubling, p = pval)
meta <- mr_meta %>% filter(method == "IVW")
mv <- mvmr %>%
  transmute(pop = Population, exposure = Exposure,
            est = if_else(Exposure == "T2D", or_per_doubling, or),
            lci = if_else(Exposure == "T2D", or_lci95_per_doubling, or_lci95),
            uci = if_else(Exposure == "T2D", or_uci95_per_doubling, or_uci95),
            p = pval)

# =========================================================
# Figure 2: main MR
# =========================================================
L <- labels$EN
meta_gap <- 1.5
mr_rows <- uvmr %>%
  mutate(pop = factor(pop, anc_order)) %>% arrange(pop) %>%
  transmute(label = unname(L$anc[as.character(pop)]), est, lci, uci, p,
            y = 1 + meta_gap + rev(seq_len(n()) - 1), shape = "circle", colour = col_t2d, bold = FALSE) %>%
  bind_rows(tibble(label = L$meta, est = meta$or_per_doubling_random, lci = meta$or_lci95_per_doubling_random,
                   uci = meta$or_uci95_per_doubling_random, p = meta$pval_random, y = 1,
                   shape = "diamond", colour = col_meta, bold = TRUE))
mr_note <- sprintf("Random-effects meta-analysis. Heterogeneity across ancestries: I<sup>2</sup> = %.1f%%, Cochran's %s %s = %s.",
                   100 * meta$I2, it("Q"), it("P"), format_p(meta$Q_pval))
forest_figure(mr_rows, NULL,
              list(list(head = L$h_anc, field = "label")),
              c(L, list(x_title = L$x_mr)),
              "Figures/Figure2.png",
              note = mr_note, meta_gap_y = 1 + meta_gap / 2)

# =========================================================
# Figure 3: multivariable MR
# =========================================================
mvmr_rows <- function(L, with_bmi) {
  per_pop <- lapply(anc_order, function(a) {
    u <- filter(uvmr, pop == a)
    r <- tibble(pop = a, method = if (with_bmi) L$uvmr else L$uvmr_t2d, exposure = L$t2d,
                est = u$est, lci = u$lci, uci = u$uci, p = u$p, shape = "circle", colour = col_t2d)
    m <- filter(mv, pop == a, exposure == "T2D")
    r <- bind_rows(r, tibble(pop = a, method = if (with_bmi) L$mvmr else L$mvmr_t2d, exposure = L$t2d,
                             est = m$est, lci = m$lci, uci = m$uci, p = m$p, shape = "triangle", colour = col_t2d))
    if (with_bmi) {
      b <- filter(mv, pop == a, exposure == "BMI")
      r <- bind_rows(r, tibble(pop = a, method = L$mvmr, exposure = L$bmi,
                               est = b$est, lci = b$lci, uci = b$uci, p = b$p, shape = "triangle", colour = col_bmi))
    }
    r
  })
  d <- bind_rows(per_pop)
  d %>% mutate(y = rev(seq_len(n())), bold = FALSE)
}
mvmr_groups <- function(rows, L) {
  rows %>% group_by(pop) %>%
    summarise(y0 = min(y), y1 = max(y), .groups = "drop") %>%
    mutate(pop = factor(pop, anc_order)) %>% arrange(pop) %>%
    mutate(label = unname(L$anc[as.character(pop)]), shade = seq_len(n()) %% 2 == 1)
}

rows <- mvmr_rows(L, with_bmi = TRUE)
forest_figure(rows, mvmr_groups(rows, L),
              list(list(head = L$h_anc, field = ".group"), list(head = L$h_method, field = "method"),
                   list(head = L$h_exp, field = "exposure")),
              c(L, list(x_title = L$x_mvmr_bmi)), "Figures/Figure3.png")
