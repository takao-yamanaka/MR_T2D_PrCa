# =========================================================
# Supplementary Figure 4. Reverse MR (PrCa -> T2D) meta-analysis with and without the disease-based cohort (BioBank Japan)
#   A  Main reverse analysis
#   B  EAS estimate after subtracting the cohort from the EAS PrCa and T2D GWAS meta-analyses (MetaSubtract)
# Both panels share the column widths and the x range.
# Output: Figures/SupplementaryFigure4.png / .pdf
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
  library(grid)
  library(ragg)
})

# =========================================================
# Fonts. Noto Sans CJK JP has no italic face: ragg uses a registered family with Liberation Sans italics for
# "P" and "Q"; cairo_pdf does not see registered families, so the PDF uses the plain family (slanted by cairo).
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
it <- function(x) if (fam_it == base_font) sprintf("*%s*", x) else sprintf("<span style='font-family:%s'>*%s*</span>", fam_it, x)

# =========================================================
# Data
# =========================================================
anc_order  <- c("EUR", "EAS", "AFR", "AMR")
anc_labels <- c(EUR = "European", EAS = "East Asian", AFR = "African", AMR = "Admixed American")
eas_sub    <- "East Asian (disease-based<br>cohort subtracted)"
meta_label <- "Meta-analysis"

sub_dir <- "07_ReverseMR_CohortSubtraction/Results"
pick_ivw <- function(path) {
  vroom(path, show_col_types = FALSE) %>%
    filter(method == "IVW") %>%
    transmute(pop = population, est = or_per_doubling, lci = or_lci95_per_doubling, uci = or_uci95_per_doubling, p = pval)
}
pick_meta <- function(path) {
  vroom(path, show_col_types = FALSE) %>%
    rename(method = 1) %>%
    filter(method == "IVW") %>%
    transmute(pop = "META", est = or_per_doubling_random, lci = or_lci95_per_doubling_random,
              uci = or_uci95_per_doubling_random, p = pval_random, I2, Q_pval)
}
res <- list(
  A = bind_rows(pick_ivw("06_ReverseMR/Results/MR_Results_Summary.tsv"),
                pick_meta("06_ReverseMR/Results/MR_MetaAnalysis.tsv")),
  B = bind_rows(pick_ivw(file.path(sub_dir, "MR_IVW_Results_Summary_EASMeta_minus_BBJ.tsv")),
                pick_meta(file.path(sub_dir, "MR_IVW_MetaAnalysis_EASMeta_minus_BBJ.tsv")))
)

# B must differ from A in EAS (and therefore in the meta-analysis) only, and its EAS row must be the MR result file
for (a in setdiff(anc_order, "EAS")) {
  stopifnot(isTRUE(all.equal(filter(res$A, pop == a), filter(res$B, pop == a), tolerance = 1e-10)))
}
eas_mr <- vroom(file.path(sub_dir, "MR/EASMeta_minus_BBJ_PrCa_T2D_MR.txt"), show_col_types = FALSE) %>%
  filter(method == "Inverse variance weighted")
stopifnot(nrow(eas_mr) == 1, isTRUE(all.equal(eas_mr$or_per_doubling, res$B$est[res$B$pop == "EAS"], tolerance = 1e-10)),
          isTRUE(all.equal(eas_mr$pval, res$B$p[res$B$pop == "EAS"], tolerance = 1e-10)))

meta_gap <- 1.5
rows_of <- function(panel) {
  d <- res[[panel]]
  n <- length(anc_order)
  d %>%
    mutate(meta = pop == "META",
           y = if_else(meta, 1, 1 + meta_gap + n - match(pop, anc_order)),
           label = case_when(meta ~ meta_label, pop == "EAS" & panel == "B" ~ eas_sub, TRUE ~ unname(anc_labels[pop])))
}
rows <- map(set_names(names(res)), rows_of)
all_rows <- bind_rows(rows)

# =========================================================
# Formatting
# =========================================================
pt   <- ggplot2::.pt
fmt3 <- function(x) formatC(x, format = "f", digits = 3)
or_text <- function(d) sprintf("%s (%s–%s)", fmt3(d$est), fmt3(d$lci), fmt3(d$uci))
format_p <- function(p) {
  vapply(p, function(x) {
    p3 <- signif(x, 3)
    parts <- strsplit(formatC(p3, format = "e", digits = 2), "e")[[1]]
    e <- as.integer(parts[2])
    if (e >= -2) formatC(p3, format = "f", digits = max(0, 2 - floor(log10(p3))))
    else sprintf("%s × 10<sup>−%d</sup>", parts[1], -e)
  }, character(1))
}
text_w <- function(x, size, bold = FALSE) {   # inches
  x <- unlist(strsplit(x, "<br>", fixed = TRUE))
  x <- gsub("<[^>]+>", "", x)
  max(textshaping::shape_text(x, family = base_font, size = size, res = 72,
                              weight = if (bold) "bold" else "normal")$metrics$width) / 72
}

dir_low  <- "Lower risk of T2D"
dir_high <- "Higher risk of T2D"
x_title  <- "OR for T2D per doubling of the genetically predicted odds of prostate cancer"
h_or     <- "OR (95% CI)"

y_head <- max(all_rows$y) + 1
y_lim  <- c(0.5, y_head + 0.55)
lr     <- range(log(c(all_rows$lci, all_rows$uci, 1)))
lim    <- exp(lr + c(-1, 1) * 0.06 * diff(lr))        # shared by A and B
step   <- if (lim[2] / lim[1] > 1.2) 0.05 else 0.02
breaks <- seq(ceiling(lim[1] / step) * step, floor(lim[2] / step) * step, step)

# =========================================================
# Sizes as in Figure 2: pt for text, inches for lengths, all times k. cairo_pdf rounds glyph positions to whole
# points, which makes the spacing of small text uneven, so the PDF is drawn k = 10 times larger and scaled down.
# =========================================================
set_scale <- function(scale) {
  k       <<- scale
  fig_w   <<- 7.2 * k
  fs_tag  <<- 12 * k
  fs_body <<- 8.5 * k
  fs_tick <<- 7.5 * k
  fs_dir  <<- 8 * k
  fs_note <<- 7.5 * k
  row_h   <<- 0.27 * k
  tag_h   <<- 0.24 * k
  dir_h   <<- 0.36 * k
  note_h  <<- 0.26 * k
  gap_h   <<- 0.16 * k    # between A and B
  margin_in <<- 0.06 * k
  pad     <<- 0.06 * k
  table_h <<- row_h * diff(y_lim)
  panel_h <<- table_h + dir_h + note_h + (0.17 + 0.22) * k   # + tick labels + axis title
  w_label <<- max(text_w(all_rows$label, fs_body), text_w(c("Ancestry", meta_label), fs_body, TRUE)) + pad + 0.14 * k
  w_or    <<- max(text_w(h_or, fs_body, TRUE), text_w(or_text(all_rows), fs_body, TRUE)) + pad + 0.15 * k
  w_p     <<- text_w("0.00 × 10−12", fs_body) + pad
  w_forest <<- fig_w - 2 * margin_in - w_label - w_or - w_p
  fig_h   <<- 2 * (tag_h + panel_h) + gap_h + 2 * margin_in
}

# =========================================================
# One panel (table + forest, direction arrows, axis title, heterogeneity note)
# =========================================================
col_t2d  <- "#1F3A68"
col_meta <- "#8B0000"
rule_col <- "grey25"

make_panel <- function(panel, fam) {
  d  <- rows[[panel]]
  m  <- filter(d, meta)
  theme_cell <- theme_void(base_family = fam) +
    theme(plot.margin = margin(0, 0, 0, 0), axis.ticks.length = unit(0, "pt"))
  ys <- scale_y_continuous(limits = y_lim, expand = c(0, 0))
  rules <- list(
    geom_hline(yintercept = y_head - 0.5, colour = rule_col, linewidth = 0.45 * k),
    geom_hline(yintercept = 0.5, colour = rule_col, linewidth = 0.45 * k),
    geom_hline(yintercept = 1 + meta_gap / 2, colour = "grey60", linewidth = 0.3 * k, linetype = "dashed")
  )
  rich <- function(data, w, bold_meta) {
    geom_richtext(data = data %>% mutate(lab = if_else(meta & bold_meta, paste0("**", lab, "**"), lab)),
                  aes(x = pad / w, y = y, label = lab), hjust = 0, size = fs_body / pt, family = fam, lineheight = 1.2,
                  fill = NA, label.colour = NA, label.padding = unit(0, "pt"))
  }
  text_col <- function(lab, head, w, bold_meta) {
    ggplot() + rules +
      annotate("richtext", x = pad / w, y = y_head, label = head, hjust = 0, size = fs_body / pt, family = fam,
               fontface = "bold", fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      rich(mutate(d, lab = lab), w, bold_meta) +
      ys + coord_cartesian(xlim = c(0, 1), expand = FALSE, clip = "off") + theme_cell
  }

  dia <- tibble(x = c(m$lci, m$est, m$uci, m$est), y = c(m$y, m$y + 0.3, m$y, m$y - 0.3))
  pts <- filter(d, !meta)
  p_forest <- ggplot() + rules +
    annotate("segment", x = 1, xend = 1, y = 0.5, yend = y_head - 0.5, colour = "grey45",
             linewidth = 0.4 * k, linetype = "dashed") +
    geom_linerange(data = pts, aes(y = y, xmin = lci, xmax = uci), colour = col_t2d, linewidth = 0.6 * k) +
    geom_point(data = pts, aes(x = est, y = y), colour = col_t2d, shape = 16, size = 2.1 * k) +
    geom_polygon(data = dia, aes(x = x, y = y), fill = col_meta, colour = col_meta, linewidth = 0.5 * k) +
    scale_x_log10(breaks = breaks, labels = function(b) formatC(b, format = "f", digits = 2)) +
    ys + coord_cartesian(xlim = lim, expand = FALSE, clip = "off") +
    theme_minimal(base_family = fam, base_size = fs_tick) +
    theme(
      panel.grid = element_blank(), axis.title = element_blank(),
      axis.text.y = element_blank(), axis.ticks.length.y = unit(0, "pt"),
      axis.text.x = element_text(size = fs_tick, colour = "grey15"),
      axis.ticks.x = element_line(colour = "grey25", linewidth = 0.35 * k),
      axis.ticks.length.x = unit(2.5 * k, "pt"),
      axis.line.x = element_line(colour = "grey25", linewidth = 0.35 * k),
      plot.margin = margin(0, 0, 0, 0)
    )

  # direction row + axis title under the forest
  u_per_in <- diff(log10(lim)) / w_forest
  d0  <- 0.08 * k * u_per_in
  len <- (max(text_w(c(dir_low, dir_high), fs_dir)) + 0.12 * k) * u_per_in
  arrows <- tibble(x0 = 10^c(-d0, d0), x1 = 10^c(-d0 - len, d0 + len), lab = c(dir_low, dir_high))
  p_dir <- ggplot(arrows) +
    geom_segment(aes(x = x0, xend = x1, y = 0.25, yend = 0.25), linewidth = 0.55 * k, colour = "grey20",
                 arrow = arrow(length = unit(0.06 * k, "in"), angle = 25, type = "closed")) +
    geom_text(aes(x = sqrt(x0 * x1), y = 0.72, label = lab), size = fs_dir / pt, family = fam, colour = "grey10") +
    scale_x_log10() + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    coord_cartesian(xlim = lim, expand = FALSE, clip = "off") + labs(x = x_title) +
    theme_void(base_family = fam) +
    theme(axis.title.x = element_text(size = fs_body, family = fam, margin = margin(t = 5 * k)),
          plot.margin = margin(0, 0, 0, 0))

  note <- sprintf("Random-effects meta-analysis. Heterogeneity across ancestries: I<sup>2</sup> = %.1f%%, Cochran’s %s %s = %s.",
                  100 * m$I2, it("Q"), it("P"), format_p(m$Q_pval))
  p_note <- ggplot() +
    annotate("richtext", x = 0, y = 0.5, label = note, hjust = 0, size = fs_note / pt, family = fam,
             fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_cell

  wrap_plots(text_col(d$label, "Ancestry", w_label, TRUE), p_forest,
             text_col(or_text(d), h_or, w_or, TRUE), text_col(format_p(d$p), it("P"), w_p, FALSE),
             p_dir, p_note) +
    plot_layout(design = c(area(1, 1), area(1, 2), area(1, 3), area(1, 4), area(2, 2), area(3, 1, 3, 4)),
                widths = unit(c(w_label, w_forest, w_or, w_p), "in"),
                heights = unit(c(table_h, dir_h, note_h), "in")) &
    theme(plot.background = element_blank())
}

draw_figure <- function(fam) {
  fam_it <<- fam
  grid.newpage()
  top <- fig_h - margin_in
  for (panel in names(rows)) {
    grid.text(panel, x = unit(margin_in, "in"), y = unit(top - tag_h / 2, "in"), just = c("left", "centre"),
              gp = gpar(fontfamily = fam, fontsize = fs_tag, fontface = "bold"))
    # labels in the family without italics spans; only "P"/"Q" use the italic family (through it())
    print(make_panel(panel, base_font),
          vp = viewport(x = 0.5, y = unit(top - tag_h, "in"), width = unit(fig_w - 2 * margin_in, "in"),
                        height = unit(panel_h, "in"), just = c("centre", "top")))
    top <- top - tag_h - panel_h - gap_h
  }
}

# =========================================================
# Save
# =========================================================
out_png <- "Figures/SupplementaryFigure4.png"
out_pdf <- sub("\\.png$", ".pdf", out_png)

set_scale(1)
agg_png(out_png, width = fig_w, height = fig_h, units = "in", res = 600, background = "white")
draw_figure(italic_font)
invisible(dev.off())
png_size <- c(fig_w, fig_h)
cat(sprintf("Column widths (in): label %.2f, forest %.2f, OR %.2f, P %.2f\n", w_label, w_forest, w_or, w_p))

set_scale(10)
big_pdf <- tempfile(fileext = ".pdf")
cairo_pdf(big_pdf, width = fig_w, height = fig_h, bg = "white")
draw_figure(base_font)
invisible(dev.off())
gs_status <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.5", "-r720",
                             sprintf("-g%dx%d", round(png_size[1] * 720), round(png_size[2] * 720)),
                             "-dPDFFitPage", paste0("-sOutputFile=", shQuote(out_pdf)), shQuote(big_pdf)))
if (gs_status != 0) stop("Ghostscript failed on ", big_pdf)

cat(sprintf("Saved: %s (+ .pdf, %.2f x %.2f in)\n", out_png, png_size[1], png_size[2]))
