# =========================================================
# Figure 1. Study overview:
#   1. Cross-ancestry MR (T2D -> PrCa) and meta-analysis
#   2. Robustness, heterogeneity and causal direction
#   3. Two-step MR screen for candidate mediators
# The layout is designed on a 1117 x 1580 grid with the origin at the top-left corner and scaled to an A4 page.
# Output: Figures/Figure1.png (A4, 300 dpi) and .pdf
# =========================================================

if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("ja_JP.UTF-8", "C.UTF-8", "en_US.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

library(grid)
library(gridtext)
library(ragg)

out_dir <- "Figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_png <- file.path(out_dir, "Figure1.png")
out_pdf <- file.path(out_dir, "Figure1.pdf")

font <- "Noto Sans CJK JP"

# =========================================================
# Page size and scaling
# =========================================================
page_w_mm <- 210
page_h_mm <- 297
W <- 1117                                   # design grid (px)
H <- round(W * page_h_mm / page_w_mm)       # 1580
s <- (page_w_mm / 25.4) / (W / 100)         # design px (0.01 in) -> A4

# Content frame shared by all sections
X0 <- 18
X1 <- W - 18

# =========================================================
# Estimates shown in the figure (IVW, OR per doubling of the odds of T2D;
# EAS after cohort subtraction from 05_CohortSubtraction)
# =========================================================
mr_dir  <- "01_MR/Results"
sub_dir <- "05_CohortSubtraction/Results"
read_tsv0 <- function(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)

anc_ivw <- subset(read_tsv0(file.path(mr_dir, "MR_Results_Summary.tsv")), method == "IVW")
sub_ivw <- subset(read_tsv0(file.path(sub_dir, "MR_IVW_Results_Summary_EASMeta_minus_BBJ.tsv")),
                  method == "IVW" & population == "EAS")
or_ci <- function(d) unlist(d[1, c("or_per_doubling", "or_lci95_per_doubling",
                                   "or_uci95_per_doubling")])
forest_est <- c(lapply(setNames(c("EUR", "EAS", "AFR", "AMR"), c("EUR", "EAS", "AFR", "AMR")),
                       function(p) or_ci(anc_ivw[anc_ivw$population == p, ])),
                list(EAS_sub = or_ci(sub_ivw)))

meta_main <- read_tsv0(file.path(mr_dir, "MR_MetaAnalysis.tsv"))
loo       <- read_tsv0(file.path(mr_dir, "MR_LeaveOneAncestryOut_PrincipalContributor.tsv"))
meta_sub  <- read_tsv0(file.path(sub_dir, "MR_IVW_MetaAnalysis_EASMeta_minus_BBJ.tsv"))
stopifnot(loo$principal_contributor[1] == "EAS")
ivw_meta <- meta_main[meta_main$method == "IVW", ]
f3 <- function(x) formatC(x, format = "f", digits = 3)
meta_or_lab <- sprintf("OR %s (%s–%s)", f3(ivw_meta$or_per_doubling_random),
                       f3(ivw_meta$or_lci95_per_doubling_random),
                       f3(ivw_meta$or_uci95_per_doubling_random))
pct <- function(x) paste0(round(100 * x), "%")
i2_vals <- c(all = pct(meta_main$I2[meta_main$method == "IVW"]),
             loo = pct(loo$I2_after_excluding[1]),
             sub = pct(meta_sub$I2[meta_sub$method == "IVW"]))

# =========================================================
# Colours
# =========================================================
col_bg        <- "#E4F9FA"   # page background
col_panel     <- "#FFFFFF"
col_panel_bd  <- "#C3C9D2"
col_panel_top <- "#2F5597"   # accent line on top of the section-2 panels
col_blue      <- "#DAE3F3"   # T2D / PrCa nodes
col_iv        <- "#DEEBF7"   # genetic variants
col_salmon    <- "#F8CBAD"   # results
col_hit_row   <- "#FFF4EC"   # table row with prioritized molecules
col_method    <- "#F1F4F8"   # method boxes (ancestry-specific MR, sensitivity table)
col_method_bd <- "#9AA6B6"
col_grey      <- "#EDEDED"   # I^2 box
col_grey_bd   <- "#A6A6A6"
col_conf      <- "#D9D9D9"   # confounders
col_bmi       <- "#EDEDED"   # BMI as second exposure in the MVMR diagram
col_bmi_arrow <- "#7F7F7F"
col_node_bd   <- "#262626"
col_orange    <- "#C55A11"   # T2D -> PrCa effect arrows, EAS markers
col_navy      <- "#1B2338"   # section badges and titles, markers
col_head      <- "#E8EDF5"   # table header
col_text      <- "#1A1A1A"
col_summary   <- "#2A4F8F"   # one-line conclusions
col_sep       <- "#1A1A1A"

# =========================================================
# Font sizes (design pt; printed size on A4 = value x 0.74)
# =========================================================
fs_badge   <- 22
fs_section <- 21
fs_summary <- 17
fs_ptitle  <- 17     # panel titles
fs_big     <- 22     # T2D / PrCa in section 1
fs_meta    <- 19
fs_label   <- 15
fs_sub     <- 14.5   # sub-headings inside panels
fs_chip    <- 13.5   # table / I^2 rows
fs_flow    <- 19
fs_step    <- 14
fs_thead   <- 14     # table header
fs_tclass  <- 15.5   # mediator class
fs_tcount  <- 16
fs_tnote   <- 13.5   # smallest text (10 pt on A4)
fs_hit     <- 15

lwd_thin <- 1.6      # connector arrows (line widths are scaled by s via `lex`)

# =========================================================
# Helpers (positions in design px, y measured downward)
# =========================================================
nx <- function(x) unit(x, "native")
ny <- function(y) unit(H - y, "native")
px_in <- function(p) unit(p / 100 * s, "inches")

# Width of a string in design px, measured by the open device (includes
# kerning); must be called inside the drawing viewport (native x = px)
str_w <- function(label, size, bold = TRUE) {
  g <- textGrob(label, gp = gpar(fontfamily = font, fontsize = size * s,
                                 fontface = if (bold) "bold" else "plain"))
  convertWidth(grobWidth(g), "native", valueOnly = TRUE)
}

# Report any text that is wider than the space it was given
check_fit <- function(label, size, avail, bold = TRUE) {
  w <- str_w(label, size, bold)
  if (w > avail) message(sprintf("Too wide (%.0f > %.0f px): %s", w, avail, label))
  invisible(w)
}

box <- function(x0, x1, y0, y1, fill, col = col_node_bd, lwd = 1.3,
                lty = "solid", r = 6) {
  grid.roundrect(x = nx((x0 + x1) / 2), y = ny((y0 + y1) / 2),
                 width = nx(x1 - x0), height = unit(y1 - y0, "native"),
                 r = px_in(r),
                 gp = gpar(fill = fill, col = col, lwd = lwd, lty = lty))
}

txt <- function(label, x, y, size, bold = TRUE, col = col_text,
                hjust = 0.5, vjust = 0.5) {
  grid.text(label, x = nx(x), y = ny(y), hjust = hjust, vjust = vjust,
            gp = gpar(fontfamily = font, fontface = if (bold) "bold" else "plain",
                      fontsize = size * s, col = col))
}

# Several centred lines; y_mid is the centre of the whole block
txt_block <- function(lines, x, y_mid, spacing, size, avail = Inf, ...) {
  y_first <- y_mid - (length(lines) - 1) * spacing / 2
  for (i in seq_along(lines)) {
    check_fit(lines[i], size, avail)
    txt(lines[i], x, y_first + (i - 1) * spacing, size, ...)
  }
}

# Rich text (mixed bold / plain), left-aligned
rich <- function(label, x, y, size, col = col_text) {
  grid.draw(richtext_grob(label, x = nx(x), y = ny(y), hjust = 0, vjust = 0.5,
                          gp = gpar(fontfamily = font, fontsize = size * s, col = col)))
}

arrow_line <- function(x0, y0, x1, y1, col = col_text, lwd = lwd_thin, len = 11,
                       lty = "solid", angle = 24) {
  grid.segments(nx(x0), ny(y0), nx(x1), ny(y1),
                arrow = arrow(angle = angle, length = px_in(len), type = "closed"),
                gp = gpar(col = col, fill = col, lwd = lwd, lty = lty,
                          linejoin = "mitre"))
}

# Block arrow drawn as a polygon (shaft + head), pointing right
block_arrow <- function(x0, x1, y, shaft = 9, head_w = 28, head_l = 28,
                        col = "black") {
  xs <- c(x0, x1 - head_l, x1 - head_l, x1, x1 - head_l, x1 - head_l, x0)
  ys <- c(y - shaft / 2, y - shaft / 2, y - head_w / 2, y,
          y + head_w / 2, y + shaft / 2, y + shaft / 2)
  grid.polygon(nx(xs), ny(ys), gp = gpar(fill = col, col = col))
}

# Box sized to its label; returns the right edge
chip <- function(label, x0, yc, size, fill, col = col_node_bd, lwd = 1.3, pad = 9) {
  w <- str_w(label, size) + 2 * pad
  box(x0, x0 + w, yc - 15, yc + 15, fill = fill, col = col, lwd = lwd, r = 4)
  txt(label, x0 + w / 2, yc, size)
  x0 + w
}

badge <- function(n, x, y, r = 26) {
  grid.circle(nx(x), ny(y), r = px_in(r), gp = gpar(fill = col_navy, col = NA))
  txt(n, x, y + 1, fs_badge, col = "white")
}

section_title <- function(n, label, y) {
  badge(n, X0 + 26, y)
  txt(label, X0 + 66, y, fs_section, col = col_navy, hjust = 0)
}

# White panel with a navy accent line on top (section 2); the title is a
# question, optionally followed by the method in smaller plain type
panel2 <- function(x0, x1, y0, y1, title, method = NULL) {
  grid.rect(nx((x0 + x1) / 2), ny((y0 + y1) / 2), nx(x1 - x0), unit(y1 - y0, "native"),
            gp = gpar(fill = col_panel, col = col_panel_bd, lwd = 1))
  grid.segments(nx(x0), ny(y0), nx(x1), ny(y0), gp = gpar(col = col_panel_top, lwd = 3.5))
  w <- check_fit(title, fs_ptitle, x1 - x0 - 24)
  txt(title, x0 + 14, y0 + 24, fs_ptitle, hjust = 0)
  if (!is.null(method)) {
    check_fit(method, fs_tnote, x1 - x0 - 28 - w - 10, bold = FALSE)
    txt(method, x0 + 14 + w + 10, y0 + 25, fs_tnote, bold = FALSE, hjust = 0)
  }
}

separator <- function(y) {
  grid.segments(nx(0), ny(y), nx(W), ny(y),
                gp = gpar(col = col_sep, lwd = 2.6, lty = "11", lineend = "butt"))
}

# =========================================================
# Drawing
# =========================================================
draw_abstract <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H), gp = gpar(lex = s)))
  grid.rect(gp = gpar(fill = col_bg, col = NA))

  # -------------------------------------------------------
  # Section 1
  # -------------------------------------------------------
  section_title("1", "Cross-ancestry MR: genetic liability to T2D → PrCa risk", 44)

  # Speech-bubble panel holding the MR diagram (tail points at the ancestry panel)
  box(X0, X1, 76, 236, fill = col_panel, col = "#8C8C8C", lwd = 1.1, r = 22)
  grid.polygon(nx(c(200, 250, 420)), ny(c(235, 254, 235)),
               gp = gpar(fill = col_panel, col = NA))
  grid.lines(nx(c(200, 250, 420)), ny(c(236, 254, 236)),
             gp = gpar(col = "#8C8C8C", lwd = 1.1))

  t2d_x  <- c(300, 512)
  prca_x <- c(866, 1076)
  conf_c <- (mean(t2d_x) + mean(prca_x)) / 2
  box(conf_c - 180, conf_c + 180, 87, 123, fill = col_conf, col = "#404040", lwd = 1.2,
      lty = "22", r = 5)
  txt("Confounders", conf_c, 105, fs_label)
  arrow_line(conf_c - 80, 123, mean(t2d_x) + 20, 144)
  arrow_line(conf_c + 80, 123, mean(prca_x) - 20, 144)

  box(44, 250, 145, 219, fill = col_iv, r = 8)
  txt_block(c("T2D", "risk variants"), 147, 182, 27, fs_label, avail = 190)
  arrow_line(250, 182, 299, 182)

  # Abbreviations are spelled out where they first appear
  box(t2d_x[1], t2d_x[2], 145, 219, fill = col_blue, r = 8)
  txt("T2D", mean(t2d_x), 171, fs_big)
  txt("Type 2 diabetes", mean(t2d_x), 202, fs_tnote + 0.5, bold = FALSE)
  box(prca_x[1], prca_x[2], 145, 219, fill = col_blue, r = 8)
  txt("PrCa", mean(prca_x), 172, fs_big)
  txt("Prostate cancer", mean(prca_x), 202, fs_tnote + 0.5, bold = FALSE)

  arrow_line(t2d_x[2], 188, prca_x[1] - 2, 188, col = col_orange, lwd = 3.6, len = 14)
  txt("Causal effect", (t2d_x[2] + prca_x[1]) / 2, 167, fs_label)

  # Ancestry-specific MR -> meta-analysis
  anc_x1 <- 658
  meta_x0 <- 790
  box(X0, anc_x1, 262, 396, fill = col_panel, col = col_panel_bd, lwd = 1.1, r = 10)
  txt("Ancestry-specific two-sample MR", X0 + 18, 284, fs_ptitle, hjust = 0)
  col_x <- list(c(X0 + 24, X0 + 310), c(X0 + 330, anc_x1 - 24))
  anc <- list(list(lab = "European (EUR)",         b = c(col_x[[1]], 322)),
              list(lab = "African (AFR)",          b = c(col_x[[2]], 322)),
              list(lab = "East Asian (EAS)",       b = c(col_x[[1]], 366)),
              list(lab = "Admixed American (AMR)", b = c(col_x[[2]], 366)))
  for (a in anc) {
    b <- a$b
    box(b[1], b[2], b[3] - 17, b[3] + 17, fill = col_method, col = col_method_bd,
        lwd = 1.1, r = 4)
    check_fit(a$lab, fs_label - 1, b[2] - b[1] - 16)
    txt(a$lab, (b[1] + b[2]) / 2, b[3], fs_label - 1)
  }
  block_arrow(anc_x1, meta_x0, 329)
  box(meta_x0, X1, 262, 396, fill = col_salmon, r = 10)
  # Pooled IVW estimate (random effects, as in the main forest plot)
  mc <- (meta_x0 + X1) / 2
  txt_block(c("Cross-ancestry", "meta-analysis"), mc, 304, 32, fs_meta, avail = X1 - meta_x0 - 20)
  txt(meta_or_lab, mc, 353, fs_label)
  txt("per doubling of T2D odds", mc, 376, fs_tnote, bold = FALSE)

  txt_block("Protective effects in EUR and EAS, and overall in the meta-analysis.",
            W / 2, 432, 0, fs_summary, avail = X1 - X0, col = col_summary)

  separator(466)

  # -------------------------------------------------------
  # Section 2
  # -------------------------------------------------------
  section_title("2", "Robustness, heterogeneity and causal direction", 498)

  L <- c(X0, 551)
  R <- c(566, X1)
  avail_sum <- diff(L) - 28
  y_r1 <- c(528, 810)
  y_r2 <- c(824, 1132)
  sum_r1 <- 760        # conclusions of row 1 are centred at the same height
  sum_r2 <- 1088       # ... and of row 2

  # --- BMI: multivariable MR with T2D and BMI as joint exposures; the orange
  #     arrow is the direct effect of T2D given BMI
  panel2(L[1], L[2], y_r1[1], y_r1[2], "Explained by BMI?", method = "(multivariable MR)")
  bx <- L[1] + 18
  box(bx, bx + 148, 580, 708, fill = col_iv, r = 8)
  txt_block(c("Variants for", "T2D and BMI"), bx + 74, 644, 25, fs_label, avail = 134)
  arrow_line(bx + 148, 602, bx + 195, 602)
  arrow_line(bx + 148, 686, bx + 195, 686)
  box(bx + 196, bx + 286, 581, 623, fill = col_blue, r = 6)
  txt("T2D", bx + 241, 602, fs_label)
  box(bx + 196, bx + 286, 665, 707, fill = col_bmi, r = 6)
  txt("BMI", bx + 241, 686, fs_label)
  box(bx + 408, bx + 498, 581, 623, fill = col_blue, r = 6)
  txt("PrCa", bx + 453, 602, fs_label)
  arrow_line(bx + 286, 602, bx + 407, 602, col = col_orange, lwd = 3.4, len = 13)
  txt("direct effect", bx + 347, 584, fs_tnote, bold = FALSE)
  arrow_line(bx + 286, 684, bx + 424, 624, col = col_bmi_arrow, lwd = 2)
  txt_block(c("Protective effect persisted", "after BMI adjustment."),
            mean(L), sum_r1, 31, fs_summary, avail = avail_sum, col = col_summary)

  # --- Sensitivity analyses: the bias and the analysis used for it
  panel2(R[1], R[2], y_r1[1], y_r1[2], "Robust to biases?")
  box(R[1] + 12, R[2] - 12, 564, 730, fill = col_method, col = col_method_bd, lwd = 1, r = 16)
  biases <- list(c("Invalid instruments",            "Weighted median"),
                 c("Horizontal pleiotropy",          "MR-Egger"),
                 c("GWAS sample overlap",            "MRlap"),
                 c("Causal-direction inconsistency", "Steiger filtering"),
                 c("Sex-specific instruments",       "Excluding sex-het. IVs"))
  bx0 <- R[1] + 26
  bx1 <- bx0 + max(vapply(biases, function(b) str_w(b[1], fs_chip, bold = FALSE),
                          numeric(1))) + 14
  txt("Potential bias", bx0, 584, fs_sub, hjust = 0)
  txt("Approach", bx1, 584, fs_sub, hjust = 0)
  grid.segments(nx(R[1] + 26), ny(598), nx(R[2] - 26), ny(598),
                gp = gpar(col = col_panel_top, lwd = 1.4))
  for (i in seq_along(biases)) {
    yb <- 615 + (i - 1) * 24.5
    txt(biases[[i]][1], bx0, yb, fs_chip, bold = FALSE, hjust = 0)
    check_fit(biases[[i]][2], fs_chip, R[2] - 22 - bx1)
    txt(biases[[i]][2], bx1, yb, fs_chip, hjust = 0)
  }
  txt_block("Generally consistent in direction.",
            mean(R), sum_r1, 0, fs_summary, avail = avail_sum, col = col_summary)

  # --- Cross-ancestry heterogeneity
  #     Left: mini forest plot of the ancestry-specific IVW estimates, with the
  #     EAS estimate after subtracting BBJ (open marker) right under EAS.
  #     Right: I^2 of the 4-ancestry meta-analysis in the three settings.
  panel2(L[1], L[2], y_r2[1], y_r2[2], "Which ancestry drives heterogeneity?")
  fx0 <- L[1] + 114
  fx1 <- L[1] + 278
  or_lim <- c(0.78, 1.08)
  fxo <- function(or) fx0 + (log(or) - log(or_lim[1])) / diff(log(or_lim)) * (fx1 - fx0)
  f_rows <- data.frame(
    lab    = c("EUR", "EAS", "excl. BBJ", "AFR", "AMR"),
    key    = c("EUR", "EAS", "EAS_sub", "AFR", "AMR"),
    y      = c(890, 914, 938, 962, 986),
    indent = c(0, 0, 12, 0, 0)
  )
  y_axis <- 1003
  grid.segments(nx(fxo(1)), ny(878), nx(fxo(1)), ny(y_axis),
                gp = gpar(col = "#7F7F7F", lwd = 1.2, lty = "22"))
  grid.segments(nx(fx0), ny(y_axis), nx(fx1), ny(y_axis), gp = gpar(col = col_text, lwd = 1.2))
  for (tk in c(0.8, 0.9, 1.0)) {
    grid.segments(nx(fxo(tk)), ny(y_axis), nx(fxo(tk)), ny(y_axis + 5),
                  gp = gpar(col = col_text, lwd = 1.2))
    txt(formatC(tk, format = "f", digits = 1), fxo(tk), y_axis + 16, fs_tnote, bold = FALSE)
  }
  txt("OR for PrCa", (fx0 + fx1) / 2, y_axis + 35, fs_tnote, bold = FALSE)
  for (k in seq_len(nrow(f_rows))) {
    rw <- f_rows[k, ]
    est <- forest_est[[rw$key]]
    col_pt <- if (rw$key %in% c("EAS", "EAS_sub")) col_orange else col_navy
    txt(rw$lab, L[1] + 18 + rw$indent, rw$y, if (rw$indent > 0) fs_tnote else fs_chip,
        bold = rw$indent == 0, hjust = 0)
    grid.segments(nx(fxo(est[2])), ny(rw$y), nx(fxo(est[3])), ny(rw$y),
                  gp = gpar(col = col_pt, lwd = 2.4))
    grid.points(nx(fxo(est[1])), ny(rw$y), pch = 21, size = px_in(12),
                gp = gpar(col = col_pt, fill = if (rw$key == "EAS_sub") "white" else col_pt,
                          lwd = 2))
  }

  ix0 <- L[1] + 292
  ix1 <- L[2] - 12
  box(ix0, ix1, 874, 1042, fill = col_grey, col = col_grey_bd, lwd = 1, r = 10)
  txt("Heterogeneity (I²)", ix0 + 14, 893, fs_sub, hjust = 0)
  i2_rows <- list(c("All 4 ancestries", i2_vals[["all"]]),
                  c("EAS left out",     i2_vals[["loo"]]),
                  c("EAS excl. BBJ",    i2_vals[["sub"]]))
  for (k in seq_along(i2_rows)) {
    yk <- 919 + (k - 1) * 23
    check_fit(i2_rows[[k]][1], fs_chip, ix1 - ix0 - 28 - 50, bold = FALSE)
    txt(i2_rows[[k]][1], ix0 + 14, yk, fs_chip, bold = FALSE, hjust = 0)
    txt(i2_rows[[k]][2], ix1 - 14, yk, fs_chip, hjust = 1)
  }
  txt_block(c("BBJ: BioBank Japan", "(disease-based cohort)"), (ix0 + ix1) / 2, 1012, 18,
            fs_tnote, avail = ix1 - ix0 - 16, bold = FALSE)

  txt_block(c("Mainly from EAS; reduced after", "removing the disease-based cohort."),
            mean(L), sum_r2, 31, fs_summary, avail = avail_sum, col = col_summary)

  # --- Causal direction
  panel2(R[1], R[2], y_r2[1], y_r2[2], "Could PrCa cause T2D?")
  cx <- mean(R)
  txt("forward MR", cx, 902, fs_label)
  box(cx - 144, cx - 64, 917, 961, fill = col_blue, r = 6)
  txt("T2D", cx - 104, 939, fs_label)
  box(cx + 64, cx + 144, 917, 961, fill = col_blue, r = 6)
  txt("PrCa", cx + 104, 939, fs_label)
  arrow_line(cx - 48, 928, cx + 48, 928, col = col_orange, lwd = 3.6, len = 13)
  arrow_line(cx + 48, 950, cx - 48, 950, lwd = 1.3, len = 8, lty = "22")
  txt("reverse MR", cx, 978, fs_label)
  txt_block(c("Small reverse association;", "T2D → PrCa more robust and consistent."),
            cx, sum_r2, 31, fs_summary, avail = avail_sum, col = col_summary)

  separator(1154)

  # -------------------------------------------------------
  # Section 3
  # -------------------------------------------------------
  section_title("3", "Two-step MR screen for candidate mediators", 1186)

  fy <- 1242
  box(140, 320, fy - 22, fy + 22, fill = col_blue, r = 6)
  txt("T2D", 230, fy, fs_flow)
  txt("STEP 1", 361, fy - 19, fs_step)
  arrow_line(330, fy, 392, fy, lwd = 2.6, len = 12)
  txt("MR", 361, fy + 19, fs_step)
  box(402, 722, fy - 22, fy + 22, fill = col_salmon, r = 6)
  txt("Candidate mediator", 562, fy, fs_flow)
  txt("STEP 2", 763, fy - 19, fs_step)
  arrow_line(732, fy, 794, fy, lwd = 2.6, len = 12)
  txt("MR", 763, fy + 19, fs_step)
  box(804, 984, fy - 22, fy + 22, fill = col_blue, r = 6)
  txt("PrCa", 894, fy, fs_flow)

  # Table: one row per mediator class
  tx  <- c(X0, 344, 740, X1)            # column edges
  ty0 <- 1284
  head_h <- 30
  row_h  <- 50
  rows <- list(
    list(class = "Cardiometabolic traits",
         count = "<b>37 / 23 / 21 / 10</b> traits", note = "(EUR / EAS / AFR / AMR)",
         hits = NULL),
    list(class = "Sex hormone–related traits",
         count = "<b>4</b> traits", note = "(EUR, men)", hits = NULL),
    list(class = "Plasma proteins",
         count = "<b>2,922</b> proteins", note = "(UKB-PPP; predominantly EUR)",
         hits = c("IL12RB1", "NME3", "TSPAN1")),
    list(class = "Plasma metabolites",
         count = "<b>1,091</b> metabolites", note = "(CLSA; EUR)",
         hits = "mannonate")
  )
  ty1 <- ty0 + head_h + length(rows) * row_h

  box(tx[1], tx[4], ty0, ty1, fill = col_panel, col = col_panel_bd, lwd = 1.1, r = 8)
  box(tx[1], tx[4], ty0, ty0 + head_h + 8, fill = col_head, col = NA, r = 8)
  grid.rect(nx(mean(tx[c(1, 4)])), ny(ty0 + head_h + 4), nx(diff(tx[c(1, 4)]) - 2),
            unit(8, "native"), gp = gpar(fill = col_panel, col = NA))
  grid.segments(nx(tx[1]), ny(ty0 + head_h), nx(tx[4]), ny(ty0 + head_h),
                gp = gpar(col = col_panel_top, lwd = 2))
  heads <- c("Mediator class", "Screened", "Prioritized")
  for (j in 1:3) txt(heads[j], tx[j] + 16, ty0 + head_h / 2, fs_thead, hjust = 0)

  for (i in seq_along(rows)) {
    r  <- rows[[i]]
    y0 <- ty0 + head_h + (i - 1) * row_h
    yc <- y0 + row_h / 2
    if (!is.null(r$hits)) {
      grid.rect(nx(mean(tx[c(1, 4)])), ny(yc), nx(diff(tx[c(1, 4)]) - 2),
                unit(row_h - 1, "native"), gp = gpar(fill = col_hit_row, col = NA))
    }
    if (i > 1) {
      grid.segments(nx(tx[1] + 1), ny(y0), nx(tx[4] - 1), ny(y0),
                    gp = gpar(col = "#D9DDE3", lwd = 1))
    }
    check_fit(r$class, fs_tclass, tx[2] - tx[1] - 24)
    txt(r$class, tx[1] + 16, yc, fs_tclass, hjust = 0)
    rich(r$count, tx[2] + 16, yc - 9, fs_tcount)
    txt(r$note, tx[2] + 16, yc + 13, fs_tnote, bold = FALSE, hjust = 0)
    if (is.null(r$hits)) {
      txt("None", tx[3] + 16, yc, fs_hit, bold = FALSE, hjust = 0)
    } else {
      x <- tx[3] + 16
      for (h in r$hits) {
        x <- chip(h, x, yc, fs_hit, fill = col_salmon, lwd = 1.6, pad = 14) + 10
      }
      if (x - 10 > tx[4] - 10) message("Prioritized chips overflow the table")
    }
  }

  txt_block("Four candidate mediators: three proteins and one metabolite.",
            W / 2, ty1 + 34, 0, fs_summary, avail = X1 - X0, col = col_summary)

  popViewport()
}

# =========================================================
# Output (A4 portrait)
# =========================================================
agg_png(out_png, width = page_w_mm, height = page_h_mm, units = "mm", res = 300,
        background = "white")
draw_abstract()
invisible(dev.off())

cairo_pdf(out_pdf, width = page_w_mm / 25.4, height = page_h_mm / 25.4, family = font)
draw_abstract()
invisible(dev.off())

cat("Saved", out_png, "and", out_pdf, "\n")
