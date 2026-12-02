# =========================================================
# Supplementary Figure 2. IVW estimates of four analyses that differ in where the instruments and the SNP-T2D effects
# come from (EUR and EAS):
#   1. T2DGGI instruments, T2DGGI effects (main analysis)
#   2. Male-specific GWAS instruments and effects (EUR: DIAMANTE, EAS: AGEN)
#   3. T2DGGI instruments, male-specific effects
#   4. T2DGGI instruments with F > 10 in the male-specific GWAS, male-specific effects
# Output: Figures/SupplementaryFigure2.png / .pdf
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
  library(grid)
  library(ragg)
})

# =========================================================
# Fonts. Noto Sans CJK JP has no italic face: ragg uses a registered family with Liberation Sans italics for
# the "P" and "F"; cairo_pdf does not see registered families, so the PDF uses the plain family (slanted by cairo).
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

# =========================================================
# Settings
# =========================================================
pops       <- c("EUR", "EAS")
pop_titles <- c(EUR = "European (EUR)", EAS = "East Asian (EAS)")
col_t2d    <- "#1F3A68"   # as in Figures 2 and 3

gwas_all  <- "T2DGGI GWAS"
gwas_male <- "Male GWAS"   # male-specific T2D GWAS (EUR: DIAMANTE, EAS: AGEN); define in the legend

# Analyses, top to bottom. iv_line2: optional second line of the first column (plotmath, for the italic "F")
analyses <- tribble(
  ~analysis,  ~iv_line1,  ~iv_line2,                                             ~effect,
  "main",     gwas_all,   '"(main analysis)"',                                   gwas_all,
  "maleonly", gwas_male,  NA_character_,                                         gwas_male,
  "alliv",    gwas_all,   NA_character_,                                         gwas_male,
  "f10iv",    gwas_all,   '"("*italic("F")*" > 10 in male GWAS)"',               gwas_male
)
iv_line2_plain <- c("(main analysis)", "(F > 10 in male GWAS)")   # for measuring the column width

head_iv     <- "Instrument\nselection"
head_effect <- "SNP–T2D\neffects"
head_nsnp   <- "No. of\ninstruments"
head_or     <- "OR (95% CI)"

# =========================================================
# Data (IVW, OR per doubling of the odds of T2D)
# =========================================================
maleonly_dir  <- "04_MaleOnlyMR/Results"
t2dggi_iv_dir <- "04_MaleOnlyMR/T2DGGI_IVs_MaleEffects/Results"
mr_dirs <- c(
  main     = "01_MR/Results/MR",
  maleonly = file.path(maleonly_dir, "MR"),
  alliv    = file.path(t2dggi_iv_dir, "AllIVs", "MR"),
  f10iv    = file.path(t2dggi_iv_dir, "F10IVs", "MR")
)

read_ivw <- function(pop, analysis) {
  vroom(file.path(mr_dirs[[analysis]], paste0(pop, "_T2D_PrCa_MR.txt")), show_col_types = FALSE) %>%
    filter(method == "Inverse variance weighted") %>%
    transmute(population = pop, analysis, nsnp, or = or_per_doubling, lci = or_lci95_per_doubling,
              uci = or_uci95_per_doubling, pval)
}
res <- expand_grid(pop = pops, analysis = analyses$analysis) %>% pmap(read_ivw) %>% list_rbind()

# =========================================================
# Formatting
# =========================================================
fmt3    <- function(x) formatC(x, format = "f", digits = 3)
or_text <- function(d) sprintf("%s (%s–%s)", fmt3(d$or), fmt3(d$lci), fmt3(d$uci))

# 3 significant digits; "a.bc x 10^-n" below 0.01 (plotmath strings)
format_p <- function(p) {
  vapply(p, function(x) {
    p3 <- signif(x, 3)
    parts <- strsplit(formatC(p3, format = "e", digits = 2), "e")[[1]]
    e <- as.integer(parts[2])
    if (e >= -2) sprintf('"%s"', formatC(p3, format = "f", digits = max(0, 2 - floor(log10(p3)))))
    else sprintf('"%s" %%*%% 10^"−%d"', parts[1], -e)
  }, character(1))
}

text_w <- function(x, bold = FALSE) {   # inches, at fs_body
  x <- unlist(strsplit(x, "\n", fixed = TRUE))
  max(textshaping::shape_text(x, family = base_font, size = fs_body, res = 72,
                              weight = if (bold) "bold" else "normal")$metrics$width) / 72
}

# =========================================================
# Sizes: pt for text, inches for lengths, all times k. cairo_pdf rounds glyph positions to whole points, which
# makes the spacing of small text uneven, so the PDF is drawn k = 10 times larger and scaled down by Ghostscript.
# =========================================================
pt     <- ggplot2::.pt
n_rows <- nrow(analyses)
y_head <- n_rows + 1.1
y_lim  <- c(0.45, y_head + 0.55)
lim    <- exp(range(log(c(res$lci, res$uci, 1))) + c(-1, 1) * 0.07 * diff(range(log(c(res$lci, res$uci, 1)))))
breaks <- seq(0.80, 1.00, 0.05)

set_scale <- function(scale) {
  k        <<- scale
  fig_w    <<- 7.2 * k
  fs_title <<- 10 * k
  fs_body  <<- 8.5 * k
  fs_tick  <<- 7.5 * k
  row_in   <<- 0.36 * k   # height of one row
  title_in <<- 0.27 * k   # ancestry title strip
  block_in <<- 0.16 * k   # gap between the two ancestry blocks
  margin_in <<- 0.06 * k
  gap_in   <<- 0.15 * k   # gap after each text column
  body_in  <<- row_in * diff(y_lim)
  w_iv     <<- max(text_w(c(analyses$iv_line1, iv_line2_plain)), text_w(head_iv, TRUE)) + gap_in
  w_effect <<- max(text_w(analyses$effect), text_w(head_effect, TRUE)) + gap_in
  w_nsnp   <<- text_w(head_nsnp, TRUE) + gap_in
  w_or     <<- max(text_w(or_text(res)), text_w(head_or, TRUE)) + 1.6 * gap_in
  w_p      <<- text_w("0.00 × 10−12")
  w_forest <<- fig_w - 2 * margin_in - w_iv - w_effect - w_nsnp - w_or - w_p
  fig_h    <<- 2 * title_in + 2 * body_in + block_in + (2 * 0.18 + 0.24) * k + 2 * margin_in
}

# =========================================================
# Figure
# =========================================================
make_figure <- function(fam) {
  theme_cell <- theme_void(base_family = fam) +
    theme(plot.margin = margin(0, 0, 0, 0), axis.ticks.length = unit(0, "pt"))
  y_scale <- scale_y_continuous(limits = y_lim, expand = c(0, 0))

  block <- function(pop) {
    d <- res %>%
      filter(population == pop) %>%
      left_join(analyses, by = "analysis") %>%
      mutate(y = n_rows + 1 - match(analysis, analyses$analysis),
             nsnp_lab = as.character(nsnp), or_lab = or_text(pick(everything())), p_lab = format_p(pval))

    title <- ggplot() +
      annotate("text", x = 0, y = 0.5, label = pop_titles[[pop]], hjust = 0, fontface = "bold",
               size = fs_title / pt, family = fam) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_cell

    cell <- function(p, head, x0 = 0, hjust = 0, head_parse = FALSE) {
      p +
        annotate("text", x = x0, y = y_head, label = head, hjust = hjust, fontface = "bold", lineheight = 1.0,
                 parse = head_parse, size = fs_body / pt, family = fam) +
        y_scale + scale_x_continuous(expand = c(0, 0)) +
        coord_cartesian(xlim = c(0, 1), clip = "off") + theme_cell
    }
    text_col <- function(field, head, x0 = 0, hjust = 0, parse = FALSE, head_parse = FALSE) {
      cell(ggplot(d) +
             geom_text(aes(x = x0, y = y + if_else(grepl("10^", .data[[field]], fixed = TRUE), 0.05, 0),
                           label = .data[[field]]), hjust = hjust, parse = parse,
                       size = fs_body / pt, family = fam),
           head, x0, hjust, head_parse)
    }

    # First column: rows with a second line are shifted up, the second line goes below
    off <- 0.21
    iv <- cell(
      ggplot(d) +
        geom_text(aes(x = 0, y = y + if_else(is.na(iv_line2), 0, off), label = iv_line1), hjust = 0,
                  size = fs_body / pt, family = fam) +
        geom_text(data = filter(d, !is.na(iv_line2)), aes(x = 0, y = y - off, label = iv_line2), hjust = 0,
                  parse = TRUE, size = fs_body / pt, family = fam),
      head_iv)

    x_nsnp <- (w_nsnp - gap_in) / 2 / w_nsnp   # counts centred under their header
    x_or   <- 0.8 * gap_in / w_or

    forest <- ggplot(d) +
      annotate("segment", x = 1, xend = 1, y = y_lim[1], yend = y_head + 0.35, colour = "grey45",
               linewidth = 0.4 * k, linetype = "dashed") +
      geom_linerange(aes(y = y, xmin = lci, xmax = uci), colour = col_t2d, linewidth = 0.6 * k) +
      geom_point(aes(x = or, y = y), colour = col_t2d, shape = 16, size = 2.1 * k) +
      scale_x_log10(breaks = breaks, labels = function(b) formatC(b, format = "f", digits = 2)) +
      y_scale +
      coord_cartesian(xlim = lim, expand = FALSE, clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_family = fam, base_size = fs_tick) +
      theme(
        panel.grid = element_blank(),
        axis.text.y = element_blank(), axis.ticks.length.y = unit(0, "pt"),
        axis.text.x = element_text(size = fs_tick, colour = "black"),
        axis.ticks.x = element_line(colour = "grey25", linewidth = 0.35 * k),
        axis.ticks.length.x = unit(2.5 * k, "pt"),
        axis.line.x = element_line(colour = "grey25", linewidth = 0.35 * k),
        plot.margin = margin(0, 0, 0, 0)
      )

    list(title, iv,
         text_col("effect", head_effect),
         text_col("nsnp_lab", head_nsnp, x0 = x_nsnp, hjust = 0.5),
         forest,
         text_col("or_lab", head_or, x0 = x_or),
         text_col("p_lab", 'bolditalic("P")', parse = TRUE, head_parse = TRUE))
  }

  # Axis title under the last block, centred on the forest column (wider than the column)
  x_mid <- (w_iv + w_effect + w_nsnp + w_forest / 2) / (fig_w - 2 * margin_in)
  axis_title <- ggplot() +
    annotate("text", x = x_mid, y = 0.5, hjust = 0.5, size = fs_body / pt, family = fam,
             label = "OR for prostate cancer per doubling of the genetically predicted odds of T2D") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_cell

  plots  <- list()
  design <- list()
  for (i in seq_along(pops)) {
    t0 <- 3 * (i - 1) + 1
    plots  <- c(plots, block(pops[i]))
    design <- c(design, list(area(t0, 1, t0, 6)), lapply(1:6, function(j) area(t0 + 1, j)))
  }
  heights <- c(head(rep(c(title_in, body_in, block_in), length(pops)), -1), 0.24 * k)
  plots   <- c(plots, list(axis_title))
  design  <- c(design, list(area(length(heights), 1, length(heights), 6)))

  wrap_plots(plots) +
    plot_layout(design = do.call(c, design),
                widths = unit(c(w_iv, w_effect, w_nsnp, w_forest, w_or, w_p), "in"),
                heights = unit(heights, "in")) &
    theme(plot.background = element_blank())
}

draw_figure <- function(fam) {
  grid.newpage()
  print(make_figure(fam), vp = viewport(x = 0.5, y = 0.5, width = unit(fig_w - 2 * margin_in, "in"),
                                        height = unit(fig_h - 2 * margin_in, "in")))
}

# =========================================================
# Save
# =========================================================
out_png <- "Figures/SupplementaryFigure2.png"
out_pdf <- sub("\\.png$", ".pdf", out_png)

set_scale(1)
agg_png(out_png, width = fig_w, height = fig_h, units = "in", res = 600, background = "white")
draw_figure(italic_font)
invisible(dev.off())
png_size <- c(fig_w, fig_h)
cat(sprintf("Column widths (in): IV %.2f, effects %.2f, n %.2f, forest %.2f, OR %.2f, P %.2f\n",
            w_iv, w_effect, w_nsnp, w_forest, w_or, w_p))

# PDF: drawn 10 times larger, then scaled to the size of the PNG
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
