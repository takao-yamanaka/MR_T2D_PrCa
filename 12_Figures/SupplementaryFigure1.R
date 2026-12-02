# =========================================================
# Supplementary Figure 1. Sex heterogeneity of the T2D instruments
#   A, B  Male vs female SNP-T2D effects of the T2DGGI instruments, EUR (A) and EAS (B); error bars are +/- 1 SE
#   C     IVW, main analysis vs after excluding the instruments with sex heterogeneity
# Output: Figures/SupplementaryFigure1.png / .pdf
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
# the "P"; cairo_pdf does not see registered families, so the PDF uses the plain family (slanted by cairo).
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

analysis_dir   <- "03_SexHeterogeneity"
T2DGGI_IVs_dir <- file.path(analysis_dir, "Sumstats_T2DGGI_IVs")
results_dir    <- file.path(analysis_dir, "Results")
main_file      <- "01_MR/Results/MR_Results_Summary.tsv"
sexhet_file    <- file.path(results_dir, "MR_Results_Summary.tsv")

het_p_threshold <- 0.05
col_sig    <- "#D55E00"   # sex heterogeneity P < 0.05
col_nonsig <- "grey35"
col_t2d    <- "#1F3A68"   # as in Figures 2 and 3

# Sizes: pt for text, inches for lengths, all times k. cairo_pdf rounds glyph positions to whole points, which
# makes the spacing of small text uneven, so the PDF is drawn k = 10 times larger and scaled down by Ghostscript.
pt <- ggplot2::.pt
set_scale <- function(scale) {
  k        <<- scale
  fig_w    <<- 7.2 * k
  fs_tag   <<- 12 * k
  fs_title <<- 10 * k
  fs_sub   <<- 8 * k
  fs_body  <<- 8.5 * k
  fs_tick  <<- 7.5 * k
  top_h    <<- 4.28 * k   # panels A and B, with their legend
  gap_h    <<- 0.10 * k
  row_in   <<- 0.33 * k   # height of one row of panel C
  title_in <<- 0.27 * k   # ancestry title strip of panel C
  block_in <<- 0.14 * k   # gap between the two ancestry blocks of panel C
  left_in  <<- 0.28 * k   # left margin of panel C (room for the "C" tag)
  right_in <<- 0.05 * k
  # panel C: row positions, column widths, height (title strips + bodies + gap + tick labels + axis title)
  body_in  <<- row_in * diff(y_lim)
  pad      <<- 0.06 * k
  w_label  <<- max(text_w(analysis_labels), text_w("Analysis", TRUE)) + 0.15 * k
  w_or     <<- max(text_w(or_text(res)), text_w("OR (95% CI)", TRUE)) + 2 * pad + 0.10 * k
  w_p      <<- text_w("0.00 × 10−12") + pad
  w_forest <<- fig_w - left_in - right_in - w_label - w_or - w_p
  bottom_h <<- 2 * title_in + 2 * body_in + block_in + (2 * 0.18 + 0.22) * k
  fig_h    <<- top_h + gap_h + bottom_h + 0.04 * k
}

# =========================================================
# Data
# =========================================================
sex_dat <- map(set_names(pops), function(pop) {
  vroom(file.path(T2DGGI_IVs_dir, paste0(pop, "_Male_Female_Meta_Combined.txt")), show_col_types = FALSE) %>%
    mutate(SexHeterogeneity = factor(
      if_else(HetPVal < het_p_threshold, "Significant", "Not Significant"),
      levels = c("Significant", "Not Significant")
    )) %>%
    arrange(desc(SexHeterogeneity))   # SNPs with sex heterogeneity on top
})

read_ivw <- function(path, analysis) {
  vroom(path, show_col_types = FALSE) %>%
    filter(method == "IVW", population %in% pops) %>%
    transmute(population, analysis, or = or_per_doubling, lci = or_lci95_per_doubling,
              uci = or_uci95_per_doubling, pval)
}
analysis_labels <- c(main   = "IVW (main analysis)",
                     sexhet = "IVW (after excluding instruments\nwith sex heterogeneity)")
res <- bind_rows(read_ivw(main_file, "main"), read_ivw(sexhet_file, "sexhet"))

# The instruments flagged in A/B must be the ones missing from the re-analysis in C
for (pop in pops) {
  n_main <- vroom(sprintf("01_MR/Results/MR/%s_T2D_PrCa_MR.txt", pop), show_col_types = FALSE)
  n_excl <- vroom(file.path(results_dir, "MR", paste0(pop, "_T2D_PrCa_MR.txt")), show_col_types = FALSE)
  n_main <- n_main$nsnp[n_main$method == "Inverse variance weighted"]
  n_excl <- n_excl$nsnp[n_excl$method == "Inverse variance weighted"]
  n_het  <- sum(sex_dat[[pop]]$SexHeterogeneity == "Significant")
  stopifnot(n_main == nrow(sex_dat[[pop]]), n_excl == n_main - n_het)
  cat(sprintf("%s: %d instruments, %d with sex heterogeneity, %d in the re-analysis\n", pop, n_main, n_het, n_excl))
}

# =========================================================
# Formatting
# =========================================================
fmt3 <- function(x) formatC(x, format = "f", digits = 3)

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
# Panels A and B
# =========================================================
make_scatter <- function(pop, fam, tag) {
  d <- sex_dat[[pop]]
  lim <- max(abs(c(d$beta_Male - d$se_Male, d$beta_Male + d$se_Male,
                   d$beta_Female - d$se_Female, d$beta_Female + d$se_Female))) * 1.04

  ggplot(d, aes(x = beta_Male, y = beta_Female, colour = SexHeterogeneity)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25 * k) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.25 * k) +
    annotate("segment", x = -lim, y = -lim, xend = lim, yend = lim, linetype = "dashed", colour = "grey45",
             linewidth = 0.35 * k) +
    # panel tag, at the height of the title (placed from the panel corner, so it stays aligned on both devices)
    annotation_custom(textGrob(tag, x = unit(-0.415 * k, "in"), y = unit(1, "npc") + unit(0.428 * k, "in"),
                               just = c("left", "centre"),
                               gp = gpar(fontfamily = fam, fontsize = fs_tag, fontface = "bold"))) +
    geom_linerange(aes(xmin = beta_Male - se_Male, xmax = beta_Male + se_Male), linewidth = 0.3 * k, alpha = 0.45) +
    geom_linerange(aes(ymin = beta_Female - se_Female, ymax = beta_Female + se_Female), linewidth = 0.3 * k, alpha = 0.45) +
    geom_point(size = 1.35 * k, alpha = 0.85, stroke = 0) +
    scale_colour_manual(
      name   = NULL,
      values = c("Significant" = col_sig, "Not Significant" = col_nonsig),
      labels = c("Significant"     = expression("Sex heterogeneity " * italic(P) < 0.05),
                 "Not Significant" = expression("Sex heterogeneity " * italic(P) >= 0.05))
    ) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2 * k))) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 5), labels = scales::label_number(style_negative = "minus")) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 5), labels = scales::label_number(style_negative = "minus")) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE, clip = "off") +
    labs(title    = pop_titles[[pop]],
         subtitle = sprintf("%d instruments from the T2DGGI GWAS\n(%d with sex heterogeneity)",
                            nrow(d), sum(d$SexHeterogeneity == "Significant")),
         x = "SNP–T2D effect (β) in males",
         y = "SNP–T2D effect (β) in females") +
    theme_bw(base_size = fs_tick, base_family = fam) +
    theme(
      plot.title       = element_text(size = fs_title, face = "bold", hjust = 0, margin = margin(b = 2 * k)),
      plot.subtitle    = element_text(size = fs_sub, colour = "black", hjust = 0, lineheight = 1.1,
                                      margin = margin(b = 4 * k)),
      axis.title       = element_text(size = fs_body, colour = "black"),
      axis.text        = element_text(size = fs_tick, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.35 * k),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.25 * k),
      panel.border     = element_rect(colour = "black", linewidth = 0.45 * k),
      legend.text      = element_text(size = fs_body, margin = margin(l = 2 * k, r = 8 * k)),
      legend.key.width = unit(0.22 * k, "in"),
      plot.margin      = margin(2 * k, 6 * k, 2 * k, 4 * k)
    )
}

make_top <- function(fam) {
  (make_scatter("EUR", fam, "A") | make_scatter("EAS", fam, "B")) +
    plot_layout(guides = "collect") +
    # patchwork's own spacing defaults are in absolute points, so they are set here to follow the scale factor
    plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(7 * k, "pt"))) &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(7 * k, "pt"))
}

# =========================================================
# Panel C
# =========================================================
n_rows   <- length(analysis_labels)
y_head   <- n_rows + 1
y_lim    <- c(0.4, y_head + 0.5)
lim      <- exp(range(log(c(res$lci, res$uci, 1))) + c(-1, 1) * 0.08 * diff(range(log(c(res$lci, res$uci, 1)))))
or_text  <- function(d) sprintf("%s (%s–%s)", fmt3(d$or), fmt3(d$lci), fmt3(d$uci))

make_forest <- function(fam, tag = NULL) {
  theme_cell <- theme_void(base_family = fam) +
    theme(plot.margin = margin(0, 0, 0, 0), axis.ticks.length = unit(0, "pt"))

  block <- function(pop, last) {
    d <- res %>%
      filter(population == pop) %>%
      mutate(y = n_rows + 1 - match(analysis, names(analysis_labels)),
             label = unname(analysis_labels[analysis]), or_lab = or_text(pick(everything())), p_lab = format_p(pval))

    title <- ggplot() +
      annotate("text", x = 0, y = 0.5, label = pop_titles[[pop]], hjust = 0, fontface = "bold",
               size = fs_title / pt, family = fam) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_cell
    if (!is.null(tag) && pop == pops[1]) {   # panel tag, left of the first ancestry title
      title <- title + annotate("text", x = -(left_in - 0.03 * k) / (fig_w - left_in - right_in), y = 0.5, label = tag,
                                hjust = 0, fontface = "bold", size = fs_tag / pt, family = fam)
    }

    text_col <- function(field, head, w, parse = FALSE, head_parse = FALSE) {
      x0 <- if (field == "label") 0 else pad / w
      ggplot(d) +
        annotate("text", x = x0, y = y_head, label = head, hjust = 0, fontface = "bold", parse = head_parse,
                 size = fs_body / pt, family = fam) +
        geom_text(aes(x = x0, y = y + if (parse) 0.05 else 0, label = .data[[field]]), hjust = 0, lineheight = 1.0, parse = parse,
                  size = fs_body / pt, family = fam) +
        scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
        coord_cartesian(xlim = c(0, 1), clip = "off") +
        scale_x_continuous(expand = c(0, 0)) + theme_cell
    }

    forest <- ggplot(d) +
      annotate("segment", x = 1, xend = 1, y = y_lim[1], yend = y_head + 0.3, colour = "grey45",
               linewidth = 0.4 * k, linetype = "dashed") +
      geom_linerange(aes(y = y, xmin = lci, xmax = uci), colour = col_t2d, linewidth = 0.6 * k) +
      geom_point(aes(x = or, y = y), colour = col_t2d, shape = 16, size = 2.1 * k, stroke = 0.5 * k) +
      scale_x_log10(breaks = seq(0.80, 1.00, 0.05), labels = function(b) formatC(b, format = "f", digits = 2)) +
      scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
      coord_cartesian(xlim = lim, expand = FALSE, clip = "off") +
      labs(x = if (last) "OR for prostate cancer per doubling of the genetically predicted odds of T2D" else NULL, y = NULL) +
      theme_minimal(base_family = fam, base_size = fs_tick) +
      theme(
        panel.grid = element_blank(),
        axis.text.y = element_blank(), axis.ticks.length.y = unit(0, "pt"),
        axis.text.x = element_text(size = fs_tick, colour = "black"),
        axis.title.x = element_text(size = fs_body, colour = "black", margin = margin(t = 4 * k)),
        axis.ticks.x = element_line(colour = "grey25", linewidth = 0.35 * k),
        axis.ticks.length.x = unit(2.5 * k, "pt"),
        axis.line.x = element_line(colour = "grey25", linewidth = 0.35 * k),
        plot.margin = margin(0, 0, 0, 0)
      )

    list(title, text_col("label", "Analysis", w_label), forest,
         text_col("or_lab", "OR (95% CI)", w_or),
         text_col("p_lab", 'bolditalic("P")', w_p, parse = TRUE, head_parse = TRUE))
  }

  plots  <- list()
  design <- list()
  for (i in seq_along(pops)) {
    t0 <- 3 * (i - 1) + 1
    plots  <- c(plots, block(pops[i], last = i == length(pops)))
    design <- c(design, list(area(t0, 1, t0, 4)), lapply(1:4, function(j) area(t0 + 1, j)))
  }
  heights <- head(rep(c(title_in, body_in, block_in), length(pops)), -1)

  wrap_plots(plots) +
    plot_layout(design = do.call(c, design), widths = unit(c(w_label, w_forest, w_or, w_p), "in"),
                heights = unit(heights, "in")) &
    theme(plot.background = element_blank())
}

# =========================================================
# Draw and save
# =========================================================
draw_forest <- function(fam, x_in, y_in, tag = NULL) {
  print(make_forest(fam, tag),
        vp = viewport(x = unit(x_in, "in"), y = unit(y_in, "in"), width = unit(fig_w - left_in - right_in, "in"),
                      height = unit(bottom_h, "in"), just = c("left", "bottom")))
}

draw_figure <- function(fam) {
  grid.newpage()
  print(make_top(fam), vp = viewport(x = 0.5, y = unit(fig_h - top_h, "in"), width = unit(fig_w, "in"),
                                     height = unit(top_h, "in"), just = c("centre", "bottom")))
  draw_forest(fam, left_in, 0.02 * k, tag = "C")
}

out_png <- "Figures/SupplementaryFigure1.png"
out_pdf <- sub("\\.png$", ".pdf", out_png)

set_scale(1)
agg_png(out_png, width = fig_w, height = fig_h, units = "in", res = 600, background = "white")
draw_figure(italic_font)
invisible(dev.off())
png_size <- c(fig_w, fig_h)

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
