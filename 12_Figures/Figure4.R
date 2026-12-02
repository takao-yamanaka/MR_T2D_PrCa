# =========================================================
# Figure 4. Two-step MR mediation flowchart: number of candidate mediators left after each step.
# Input : Figures/Figure4_Counts.tsv (12_Figures/Figure4_Counts.py)
# Output: Figures/Figure4.png
# The protein input is shown as 2,922 proteins; the count table has the 2,940 analysed Olink assays, and the later rows
# count assays. Metabolites end at the direction step (colocalisation was used for protein selection only).
# =========================================================

# =========================================================
# Locale: make sure that non-ASCII labels are handled as UTF-8
# (Rscript inherits the shell locale, which may be plain "C")
# =========================================================
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("ja_JP.UTF-8", "C.UTF-8", "en_US.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

library(grid)
library(gridtext)
library(ragg)

# =========================================================
# Fonts
# =========================================================
font_main <- "Noto Sans CJK JP"

# Italic "q": Noto Sans CJK JP has no italic face, so take the italic faces from Liberation Sans
# (no spaces or "+" in the name: gridtext span styles silently ignore such family names)
font_italic <- "NotoCJKItalicLatin"
systemfonts::register_font(
  name       = font_italic,
  plain      = systemfonts::match_fonts(font_main)$path,
  bold       = systemfonts::match_fonts(font_main, weight = "bold")$path,
  italic     = systemfonts::match_fonts("Liberation Sans", italic = TRUE)$path,
  bolditalic = systemfonts::match_fonts("Liberation Sans", italic = TRUE, weight = "bold")$path
)


# =========================================================
# Counts (main criteria)
# =========================================================
cnt <- read.delim("Figures/Figure4_Counts.tsv", na.strings = "NA", stringsAsFactors = FALSE)

ancestries <- c("EUR", "EAS", "AFR", "AMR")
col_prot   <- 6
col_met    <- 7
col_keys <- data.frame(
  class      = c(rep("cardiometabolic", 4), "sex_hormones", "proteins", "metabolites"),
  population = c(ancestries, "EUR", "combined", "EUR")
)
get_counts <- function(field) {
  vapply(seq_len(nrow(col_keys)), function(i) {
    v <- cnt[cnt$class == col_keys$class[i] & cnt$population == col_keys$population[i], field]
    if (length(v) != 1) stop("missing count: ", col_keys$class[i], " ", col_keys$population[i], " ", field)
    as.integer(v)
  }, integer(1))
}

n_input <- get_counts("n")
n_input[col_prot] <- 2922L   # proteins (the table has 2,940 assays)
n_s1    <- get_counts("step1_fdr")
n_s1s   <- get_counts("step1_pass")
n_s2    <- get_counts("step2_fdr")
n_s2s   <- get_counts("step2_pass")
n_neg   <- get_counts("negative_mediation")
v <- cnt$coloc_pass[cnt$class == "proteins"]
if (length(v) != 1) stop("missing colocalisation count")
n_coloc <- if (is.na(v)) 0L else as.integer(v)

# Final findings: metabolites end at the negative-mediation step, proteins at colocalisation
final_neg <- if (n_neg[col_met] > 0) col_met else integer(0)

# =========================================================
# Colours
# =========================================================
col_fill <- c(
  input   = "#E7E6E6",
  step1   = "#DAF2D0",
  step2   = "#D9EEF7",
  mediate = "#FCE4D6",
  coloc   = "#F4B183",
  cell    = "white",
  final   = "#FDE9E9"
)
col_line  <- "#595959"   # box borders
col_zero  <- "#A6A6A6"   # greyed-out zero counts
col_unit  <- "#595959"   # units in the header
col_final <- "#C00000"   # final findings

italic_q <- sprintf("<span style='font-family:%s'>*q*</span>", font_italic)

# =========================================================
# Labels
# =========================================================
L <- list(
  out    = "Figures/Figure4.png",
  family = font_main,
  cardio = "Cardiometabolic traits", cardio_unit = "(no. of traits)",
  others = c("Sex hormone–<br>related traits", "Plasma<br>proteins", "Plasma<br>metabolites"),
  units  = c("(no. of traits)", "(no. of proteins)", "(no. of metabolites)"),
  cohort = c("", "UKB-PPP", "CLSA"),
  sep    = ": ",
  banner = list(
    list("**Candidates analyzed**", NULL),
    list("**Step 1 MR (T2D → candidate mediator)**", paste0("significant after FDR correction (", italic_q, " < 0.05)")),
    list("**Step 1 MR sensitivity analyses**", "heterogeneity, directional pleiotropy and Steiger filtering"),
    list("**Step 2 MR (candidate mediator → PrCa)**", paste0("significant after FDR correction (", italic_q, " < 0.05)")),
    list("**Step 2 MR sensitivity analyses**", NULL),
    list("**Direction consistent with the overall MR estimate** (Step 1 β × Step 2 β &lt; 0)", NULL)
  ),
  coloc  = "**Colocalization** (proteins only)",
  col_w  = c(rep(0.9, 4), 1.8, 1.8, 1.8)
)

step_counts <- list(n_input, n_s1, n_s1s, n_s2, n_s2s, n_neg)
step_fill   <- col_fill[c("input", "step1", "step1", "step2", "step2", "mediate")]
step_final  <- list(integer(0), integer(0), integer(0), integer(0), integer(0), final_neg)

# =========================================================
# Geometry (inches) and text sizes
# =========================================================
fs_text  <- 14     # headers and banner titles
fs_sub   <- 13     # banner notes
fs_unit  <- 12     # units in the header
fs_num   <- 16     # counts
line_h   <- 0.25   # height of one 14 pt text line, incl. leading
pad_v    <- 0.09   # vertical padding inside a box
margin   <- 0.12
header_h <- 4 * line_h + 0.16
arrow_h  <- 0.30
lwd_box  <- 1.0
lwd_final <- 3.0
arrow_col <- "#404040"

box_h    <- function(n_lines) n_lines * line_h + 2 * pad_v
banner_h <- box_h(1.1)
row_h    <- box_h(1.1)

text_w <- function(x, size, family) {
  x <- gsub("&lt;", "<", gsub("<[^>]+>", " ", gsub("\\*\\*", "", x)))
  max(textshaping::shape_text(x, family = family, size = size, res = 72,
                              weight = "bold")$metrics$width) / 72
}

# =========================================================
# Draw the figure
# =========================================================
render <- function(L) {
  col_w   <- L$col_w
  col_x0  <- margin + c(0, cumsum(col_w)[-length(col_w)])
  col_xc  <- col_x0 + col_w / 2
  total_w <- sum(col_w)
  anc_w   <- sum(col_w[seq_along(ancestries)])
  n_steps <- length(step_counts)

  fig_w <- total_w + 2 * margin
  fig_h <- margin + header_h + n_steps * (banner_h + row_h) + (n_steps - 1) * arrow_h +
    arrow_h + row_h + margin

  draw_box <- function(x0, y_top, w, h, fill, lwd = lwd_box, col = col_line) {
    grid.rect(x = x0, y = fig_h - y_top, width = w, height = h,
              just = c("left", "top"), default.units = "in",
              gp = gpar(fill = fill, col = col, lwd = lwd, linejoin = "mitre"))
  }
  draw_text <- function(s, xc, yc, size = fs_text) {
    grid.draw(richtext_grob(
      s, x = unit(xc, "in"), y = unit(fig_h - yc, "in"),
      hjust = 0.5, vjust = 0.5, halign = 0.5,
      gp = gpar(fontfamily = L$family, fontsize = size, lineheight = 1.15)
    ))
  }
  unit_markup <- function(s) sprintf("<span style='font-size:%dpt; color:%s'>%s</span>", fs_unit, col_unit, s)
  banner_markup <- function(b) {
    if (is.null(b[[2]])) return(b[[1]])
    sprintf("%s<span style='font-size:%dpt'>%s%s</span>", b[[1]], fs_sub, L$sep, b[[2]])
  }
  draw_arrow <- function(xc, y_top, h = arrow_h) {
    shaft_w <- 0.12; head_w <- 0.34; head_h <- 0.12; gap <- 0.04
    y0 <- y_top + gap; y1 <- y_top + h - gap; yh <- y1 - head_h
    xs <- xc + c(-shaft_w, shaft_w, shaft_w, head_w, 0, -head_w, -shaft_w) / 2
    ys <- c(y0, y0, yh, yh, y1, yh, yh)
    grid.polygon(xs, fig_h - ys, default.units = "in", gp = gpar(fill = arrow_col, col = arrow_col))
  }
  draw_count <- function(n, i, y_top, final = FALSE) {
    lab <- formatC(n, format = "d", big.mark = ",")
    if (final) {
      draw_box(col_x0[i], y_top, col_w[i], row_h, col_fill[["final"]], lwd = lwd_final, col = col_final)
      lab <- sprintf("<span style='color:%s'>**%s**</span>", col_final, lab)
    } else {
      draw_box(col_x0[i], y_top, col_w[i], row_h, col_fill[["cell"]])
      if (n == 0) lab <- sprintf("<span style='color:%s'>%s</span>", col_zero, lab)
    }
    draw_text(lab, col_xc[i], y_top + row_h / 2, size = fs_num)
  }
  draw_counts <- function(counts, y_top, final) {
    idx <- seq_along(counts)
    for (i in c(setdiff(idx, final), final)) draw_count(counts[i], i, y_top, final = i %in% final)
  }

  # Width checks (bold measurement, so slightly conservative)
  for (b in L$banner) {
    if (text_w(banner_markup(b), fs_text, L$family) > total_w - 0.2)
      warning(L$out, ": banner too wide: ", b[[1]])
  }
  for (j in seq_along(L$others)) {
    w <- max(text_w(strsplit(L$others[j], "<br>")[[1]], fs_text, L$family), text_w(L$units[j], fs_unit, L$family))
    if (w > col_w[4 + j] - 0.1) warning(L$out, ": header too wide: ", L$others[j])
  }

  agg_png(L$out, width = fig_w, height = fig_h, units = "in", res = 300, background = "white")
  grid.newpage()
  y <- margin

  # Header. Lines 1-3: titles and units; line 4: ancestries / cohorts under a rule.
  y_rule <- y + 3 * line_h + 0.06
  y_l4   <- y + 3.5 * line_h + 0.12
  draw_text(paste0("**", L$cardio, "**<br>", unit_markup(L$cardio_unit)), margin + anc_w / 2, y + 1.5 * line_h)
  grid.lines(x = margin + c(0.08, anc_w - 0.08), y = fig_h - y_rule,
             default.units = "in", gp = gpar(col = col_line, lwd = 1))
  for (i in seq_along(ancestries)) draw_text(paste0("**", ancestries[i], "**"), col_xc[i], y_l4)
  for (j in seq_along(L$others)) {
    i <- length(ancestries) + j
    lab <- paste0("**", L$others[j], "**<br>", unit_markup(L$units[j]))
    if (nzchar(L$cohort[j])) {
      draw_text(lab, col_xc[i], y + 1.5 * line_h)
      grid.lines(x = col_x0[i] + c(0.10, col_w[i] - 0.10), y = fig_h - y_rule,
                 default.units = "in", gp = gpar(col = col_line, lwd = 1))
      draw_text(paste0("**", L$cohort[j], "**"), col_xc[i], y_l4)
    } else {
      draw_text(lab, col_xc[i], y + header_h / 2)   # no cohort line: centre over the whole header
    }
  }
  y <- y + header_h

  # Analysed candidates -> negative mediation
  for (k in seq_len(n_steps)) {
    if (k > 1) {
      draw_arrow(margin + total_w / 2, y)
      y <- y + arrow_h
    }
    draw_box(margin, y, total_w, banner_h, step_fill[[k]])
    draw_text(banner_markup(L$banner[[k]]), margin + total_w / 2, y + banner_h / 2)
    y <- y + banner_h
    draw_counts(step_counts[[k]], y, step_final[[k]])
    y <- y + row_h
  }

  # Colocalisation (proteins only): label to the left of the protein column, count under it
  draw_arrow(col_xc[col_prot], y)
  y <- y + arrow_h
  label_w <- col_x0[col_prot] - margin
  draw_box(margin, y, label_w, row_h, col_fill[["coloc"]])
  draw_text(L$coloc, margin + label_w / 2, y + row_h / 2)
  draw_count(n_coloc, col_prot, y, final = TRUE)

  invisible(dev.off())
  cat(sprintf("Saved: %s (%.2f x %.2f in)\n", L$out, fig_w, fig_h))
}

render(L)
