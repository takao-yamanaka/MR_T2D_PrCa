# =========================================================
# Supplementary Figure 5. Two-step MR estimates of fasting insulin, IGF-1 and testosterone, by ancestry
# One plot: a header row per mediator (fasting insulin, insulin-like growth factor 1, total testosterone,
# bioavailable testosterone) with its ancestry rows below. Layout as Figure 5. Columns: Step 1 MR beta (95% CI) per
# doubling of T2D odds | unadjusted P | Step 2 MR OR (95% CI) for PrCa (log scale) | unadjusted P. P values are the
# nominal IVW (Wald ratio with one IV) P values, not FDR-adjusted.
# Inputs: 08_TwoStepMR_CardioMetabolic/MR_Results_Summary, 09_TwoStepMR_SexHormones/MR_Results_Summary
# Output: Figures/SupplementaryFigure5.png (600 dpi) and .pdf
# =========================================================

if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "ja_JP.UTF-8")) {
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
# Fonts. Noto Sans CJK JP has no italic face: ragg uses a registered family with Liberation Sans italics for
# "P"; cairo_pdf does not see registered families, so the PDF uses the plain family (slanted by cairo).
# =========================================================
base_font   <- "Noto Sans CJK JP"
italic_font <- "NotoCJKItalicLatin"
systemfonts::register_font(
  name       = italic_font,
  plain      = systemfonts::match_fonts(base_font)$path,
  bold       = systemfonts::match_fonts(base_font, weight = "bold")$path,
  italic     = systemfonts::match_fonts("Liberation Sans", italic = TRUE)$path,
  bolditalic = systemfonts::match_fonts("Liberation Sans", italic = TRUE, weight = "bold")$path
)
it <- function(x, fam) if (fam == base_font) sprintf("*%s*", x) else sprintf("<span style='font-family:%s'>*%s*</span>", fam, x)

# =========================================================
# Input / output
# =========================================================
traits <- tribble(
  ~dir,                                            ~trait,                          ~title,
  "08_TwoStepMR_CardioMetabolic/MR_Results_Summary", "fasting_insulin_adj_BMI",      "Fasting insulin",
  "08_TwoStepMR_CardioMetabolic/MR_Results_Summary", "insulin_like_growth_factor_1", "Insulin-like growth factor 1",
  "09_TwoStepMR_SexHormones/MR_Results_Summary",     "total_testosterone",           "Total testosterone",
  "09_TwoStepMR_SexHormones/MR_Results_Summary",     "bioavailable_testosterone",    "Bioavailable testosterone"
)
anc_order  <- c("EUR", "EAS", "AFR", "AMR")
anc_labels <- c(EUR = "European", EAS = "East Asian", AFR = "African", AMR = "Admixed American")   # as in Figure 2

out_png <- "Figures/SupplementaryFigure5.png"
out_pdf <- sub("\\.png$", ".pdf", out_png)

# =========================================================
# Data: per mediator, a header row and one row per ancestry with a Step 1 or Step 2 estimate
# =========================================================
read_step <- function(dir, file) {
  vroom(file.path(dir, file), delim = "\t", show_col_types = FALSE, na = "NA")
}
groups <- lapply(seq_len(nrow(traits)), function(i) {
  tr <- traits[i, ]
  s1 <- read_step(tr$dir, "Step1MR_Results.tsv") %>%
    filter(trait == tr$trait) %>%
    transmute(population,
              b1 = coalesce(IVW_beta_per_doubling, Wald_ratio_beta_per_doubling),
              se1 = coalesce(IVW_se_per_doubling, Wald_ratio_se_per_doubling),
              p1 = coalesce(IVW_pval, Wald_ratio_pval))
  s2 <- read_step(tr$dir, "Step2MR_Results.tsv") %>%
    filter(trait == tr$trait) %>%
    transmute(population,
              b2 = coalesce(IVW_beta, Wald_ratio_beta),
              se2 = coalesce(IVW_se, Wald_ratio_se),
              p2 = coalesce(IVW_pval, Wald_ratio_pval))
  d <- full_join(s1, s2, by = "population") %>%
    filter(population %in% anc_order, !is.na(b1) | !is.na(b2)) %>%
    mutate(population = factor(population, levels = anc_order)) %>%
    arrange(population) %>%
    mutate(label = unname(anc_labels[as.character(population)]), head = FALSE)
  if (nrow(d) == 0) stop("no estimates for ", tr$trait)
  bind_rows(tibble(label = tr$title, head = TRUE), d) %>% mutate(group = i)
})
rows <- bind_rows(groups) %>%
  mutate(y   = rev(seq_len(n())),
         lo1 = b1 - 1.96 * se1, hi1 = b1 + 1.96 * se1,
         or  = exp(b2), lo2 = exp(b2 - 1.96 * se2), hi2 = exp(b2 + 1.96 * se2))

# =========================================================
# Style (as Figure 5; sizes in pt and inches for a 7.2-in-wide figure, all times k).
# cairo_pdf rounds glyph positions to whole points, which makes the spacing of small text uneven, so the PDF is
# drawn k = 10 times larger and scaled down by Ghostscript.
# =========================================================
pt         <- ggplot2::.pt
point_col  <- "#18B7C9"
shade_col  <- "grey93"

set_scale <- function(scale) {
  k          <<- scale
  fs_body    <<- 9 * k      # row labels, P values
  fs_head    <<- 9 * k      # column headers
  fs_span    <<- 9.5 * k    # Step spanners
  fs_tick    <<- 7.5 * k
  point_size <<- 2.6 * k
  ci_lw      <<- 0.75 * k
  ref_lw     <<- 0.5 * k
  grid_lw    <<- 0.35 * k
  fig_w      <<- 7.2 * k
  # label column: mediator headers (bold) start 0.09 in and ancestry labels 0.23 in from its left edge; 8 pt of plot margins
  head_in    <- 0.09
  anc_in     <- 0.23
  text_in    <- function(x, bold = FALSE) max(systemfonts::string_width(x, family = base_font, size = 9, res = 72, bold = bold)) / 72
  lab_in     <- max(head_in + text_in(traits$title, bold = TRUE), anc_in + text_in(anc_labels)) + 0.08
  head_x     <<- head_in / lab_in
  anc_x      <<- anc_in / lab_in
  lab_w      <<- (lab_in + 8 / 72) * k
  p_w        <<- 1.05 * k
  for_w      <<- (fig_w - 0.1 * k - lab_w - 2 * p_w) / 2
  row_h      <<- 0.34 * k   # inches per row
  h_span <<- 0.30 * k; h_sub <<- 0.24 * k
  axis_h     <<- 0.22 * k   # tick marks + labels under the plot (outside the plot area)
  fig_h      <<- 0.08 * k + h_span + h_sub + nrow(rows) * row_h + axis_h + 0.06 * k
}

format_p <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("–")
    p3 <- signif(x, 3)
    parts <- strsplit(formatC(p3, format = "e", digits = 2), "e")[[1]]
    e <- as.integer(parts[2])
    if (e >= -2) formatC(p3, format = "f", digits = max(0, 3 - 1 - floor(log10(abs(p3)))))
    else sprintf("%s × 10<sup>−%d</sup>", parts[1], -e)
  }, character(1))
}

or_labels <- function(b) {
  ifelse(abs(b * 10 - round(b * 10)) < 1e-9, formatC(b, format = "f", digits = 1),
         formatC(b, format = "f", digits = 2))
}
beta_labels <- function(b) format(b, trim = TRUE, scientific = FALSE)

# x breaks: the densest candidate whose tick labels keep at least 0.08 in apart (measured at k = 1)
fit_breaks <- function(lim, candidates, labeller, log_x = FALSE) {
  tr     <- if (log_x) log else identity
  axis_w <- (for_w - 8 * k / 72) / k
  for (b in candidates) {
    b <- b[b >= lim[1] & b <= lim[2]]
    if (length(b) < 2) next
    pos  <- (tr(b) - tr(lim[1])) / diff(tr(lim)) * axis_w
    w    <- systemfonts::string_width(labeller(b), family = base_font, size = fs_tick / k, res = 72) / 72
    gaps <- diff(pos) - (head(w, -1) + tail(w, -1)) / 2
    if (all(gaps >= 0.08)) return(b)
  }
  b
}
# Step 1: pretty breaks, else every second of them (keeping 0), else coarser pretty breaks
beta_breaks <- function(lim) {
  b <- pretty(lim, 5)
  fit_breaks(lim, list(b, b[round(b / diff(b)[1]) %% 2 == 0], pretty(lim, 3), pretty(lim, 2)), beta_labels)
}
# Step 2 on a log scale: doubling steps for a wide range, sqrt(2) steps for a medium range, otherwise pretty breaks
or_breaks <- function(lim) {
  doubling <- c(0.125, 0.25, 0.5, 1, 2, 4, 8)
  cand <- if (lim[2] / lim[1] > 4) list(doubling)
          else if (lim[2] / lim[1] > 2) list(c(0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4), doubling)
          else lapply(4:2, function(n) pretty(lim, n))
  fit_breaks(lim, cand, or_labels, log_x = TRUE)
}

pad_lin <- function(v, f = 0.10) { r <- range(v, na.rm = TRUE); r + c(-1, 1) * diff(r) * f }
pad_log <- function(v, f = 0.10) exp(pad_lin(log(v), f))

themes <- function() {
  list(
    forest = theme_minimal(base_size = fs_tick, base_family = base_font) +
      theme(
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_line(linetype = "dotted", colour = "grey70", linewidth = grid_lw),
        axis.title         = element_blank(),
        axis.text.y        = element_blank(),
        axis.text.x        = element_text(size = fs_tick, colour = "grey20"),
        axis.ticks.x       = element_line(colour = "grey40", linewidth = grid_lw),
        axis.ticks.length.x = unit(2 * k, "pt"),
        axis.ticks.length.y = unit(0, "pt"),
        plot.margin        = margin(0, 4 * k, 0, 4 * k)
      ),
    text = theme_void(base_family = base_font) +
      theme(plot.margin = margin(0, 4 * k, 0, 4 * k), axis.ticks.length = unit(0, "pt"))
  )
}

# =========================================================
# 5 plots (label | Step 1 forest | P | Step 2 forest | P)
# =========================================================
make_rows <- function(d, th) {
  n    <- nrow(d)
  ylim <- c(0.5, n + 0.5)
  shade <- tibble(y = d$y[d$group %% 2 == 0])   # every second mediator
  bg_at <- function(xmin) geom_rect(data = shade, aes(xmin = xmin, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
                                    inherit.aes = FALSE, fill = shade_col, colour = NA)
  bg     <- bg_at(-Inf)
  bg_log <- bg_at(0)   # a log axis needs xmin = 0 (log(-Inf) is NaN)
  ys <- scale_y_continuous(limits = ylim, expand = c(0, 0))
  est <- filter(d, !head)
  d1 <- filter(est, !is.na(b1))
  d2 <- filter(est, !is.na(b2))

  lim1 <- pad_lin(c(d1$lo1, d1$hi1, 0))
  lim2 <- pad_log(c(d2$lo2, d2$hi2, 1))

  p_lab <- ggplot(d, aes(y = y)) + bg +
    geom_text(data = filter(d, head), aes(x = head_x, label = label), hjust = 0, size = fs_body / pt,
              family = base_font, fontface = "bold") +
    geom_text(data = est, aes(x = anc_x, label = label), hjust = 0, size = fs_body / pt, family = base_font) +
    ys + coord_cartesian(xlim = c(0, 1), expand = FALSE, clip = "off") + th$text

  p_s1 <- ggplot(d1) + bg +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = ref_lw) +
    geom_errorbarh(aes(y = y, xmin = lo1, xmax = hi1), height = 0, linewidth = ci_lw, colour = point_col) +
    geom_point(aes(x = b1, y = y), shape = 18, size = point_size, colour = point_col) +
    scale_x_continuous(breaks = beta_breaks(lim1), labels = beta_labels) +
    ys + coord_cartesian(xlim = lim1, clip = "off") + th$forest

  p_s2 <- ggplot(d2) + bg_log +
    geom_vline(xintercept = 1, colour = "grey35", linewidth = ref_lw) +
    geom_errorbarh(aes(y = y, xmin = lo2, xmax = hi2), height = 0, linewidth = ci_lw, colour = point_col) +
    geom_point(aes(x = or, y = y), shape = 18, size = point_size, colour = point_col) +
    scale_x_log10(breaks = or_breaks(lim2), labels = or_labels) +
    ys + coord_cartesian(xlim = lim2, clip = "off") + th$forest

  p_p <- function(p) {
    ggplot(mutate(est, lab = format_p(p)), aes(y = y)) + bg +
      geom_richtext(aes(x = 0.04, label = lab), hjust = 0, size = fs_body / pt, family = base_font,
                    fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      ys + coord_cartesian(xlim = c(0, 1), clip = "off") + th$text
  }
  list(p_lab, p_s1, p_p(est$p1), p_s2, p_p(est$p2))
}

build_figure <- function(fam_it) {
  th <- themes()
  text_strip <- function(label, x = 0, hjust = 0, size = fs_head, rule = FALSE) {
    g <- ggplot() +
      geom_richtext(aes(x = x, y = if (rule) 0.62 else 0.5, label = label), hjust = hjust,
                    size = size / pt, family = base_font, fontface = "bold",
                    fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + th$text
    if (rule) g <- g + annotate("segment", x = 0.02, xend = 0.98, y = 0.12, yend = 0.12,
                                colour = "grey30", linewidth = 0.4 * k)
    g
  }
  blank <- function() ggplot() + th$text

  sub_p <- text_strip(paste0("Unadjusted ", it("P", fam_it)), x = 0.04)
  plots  <- c(list(blank(), text_strip("Step 1 MR (T2D → mediator)", x = 0.5, hjust = 0.5, size = fs_span, rule = TRUE),
                   text_strip("Step 2 MR (mediator → PrCa)", x = 0.5, hjust = 0.5, size = fs_span, rule = TRUE)),
              list(blank(), text_strip("β (95% CI)", x = 0.5, hjust = 0.5), sub_p,
                   text_strip("OR (95% CI)", x = 0.5, hjust = 0.5), sub_p),
              make_rows(rows, th))
  design  <- c(area(1, 1), area(1, 2, 1, 3), area(1, 4, 1, 5),
               area(2, 1), area(2, 2), area(2, 3), area(2, 4), area(2, 5),
               area(3, 1), area(3, 2), area(3, 3), area(3, 4), area(3, 5))
  wrap_plots(plots) +
    plot_layout(design = design, widths = c(lab_w, for_w, p_w, for_w, p_w),
                heights = unit(c(h_span, h_sub, 1), c("in", "in", "null"))) +
    plot_annotation(theme = theme(plot.margin = margin(5.5 * k, 5.5 * k, 5.5 * k, 5.5 * k))) &
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# =========================================================
# Save
# =========================================================
dir.create("Figures", showWarnings = FALSE)
set_scale(1)
ggsave(out_png, build_figure(italic_font), width = fig_w, height = fig_h, dpi = 600, device = ragg::agg_png, bg = "white")
png_size <- c(fig_w, fig_h)

set_scale(10)
big_pdf <- tempfile(fileext = ".pdf")
ggsave(big_pdf, build_figure(base_font), width = fig_w, height = fig_h, device = cairo_pdf, bg = "white", limitsize = FALSE)
gs_status <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.5", "-r720",
                             sprintf("-g%dx%d", round(png_size[1] * 720), round(png_size[2] * 720)),
                             "-dPDFFitPage", paste0("-sOutputFile=", shQuote(out_pdf)), shQuote(big_pdf)))
if (gs_status != 0) stop("Ghostscript failed on ", big_pdf)
cat(sprintf("Saved: %s (+ .pdf, %.2f x %.2f in)\n", out_png, png_size[1], png_size[2]))
