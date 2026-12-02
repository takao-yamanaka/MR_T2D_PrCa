# =========================================================
# Figure 5. Two-step MR estimates of the candidate mediators
#   A: plasma proteins, UKB-PPP (combined): candidate proteins with colocalisation evidence (PP.H4 >= 0.8)
#   B: plasma metabolite, CLSA: candidate metabolite (mannonate)
# Columns: Step 1 MR beta (95% CI) per doubling of T2D odds | FDR-adjusted P | Step 2 MR OR (95% CI) for PrCa (log scale) |
#          FDR-adjusted P. The CLSA name "mannonate*" (* = identified without a reference standard) is shown as "Mannonate".
# Output: Figures/Figure5.png (600 dpi) and .pdf
# =========================================================

if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "ja_JP.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

library(tidyverse)
library(vroom)
library(patchwork)
library(ggtext)
library(ragg)

# =========================================================
# Fonts: Noto Sans CJK JP (as in Figure 4), italic Latin from Liberation Sans for "P"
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
it <- function(x) sprintf("<span style='font-family:%s'>*%s*</span>", italic_font, x)

# =========================================================
# Input / output
# =========================================================
prot_file  <- "10_TwoStepMR_Proteins/TwoStepMR_Results/TwoStepMR_NegativeMediationEffect_Proteins.tsv"
coloc_file <- "10_TwoStepMR_Proteins/Colocalization/Results/ColocalizationAnalysis_SelectedMethod_Summary_All_Proteins.txt"
met_file   <- "11_TwoStepMR_Metabolites/TwoStepMR_Results/TwoStepMR_NegativeMediationEffect_Metabolites.tsv"
coloc_threshold <- 0.8

out_png <- "Figures/Figure5.png"
out_pdf <- sub("\\.png$", ".pdf", out_png)

# =========================================================
# Data
# =========================================================
coloc <- vroom(coloc_file, delim = "\t", show_col_types = FALSE, na = "NA") %>%
  select(ProteinID, pp_h4 = PP.H4)

prot <- vroom(prot_file, delim = "\t", show_col_types = FALSE, na = "NA") %>%
  left_join(coloc, by = "ProteinID") %>%
  filter(!is.na(pp_h4), pp_h4 >= coloc_threshold) %>%
  transmute(label = gene,
            b1 = Step1MR_beta_per_doubling, se1 = Step1MR_se_per_doubling, q1 = Step1MR_FDR_qval,
            b2 = Step2MR_beta, se2 = Step2MR_se, q2 = Step2MR_FDR_qval)

met <- vroom(met_file, delim = "\t", show_col_types = FALSE, na = "NA") %>%
  transmute(label = str_to_sentence(str_remove(Metabolite, "\\*$")),
            b1 = Step1MR_beta_per_doubling, se1 = Step1MR_se_per_doubling, q1 = Step1MR_FDR_qval,
            b2 = Step2MR_beta, se2 = Step2MR_se, q2 = Step2MR_FDR_qval)

if (nrow(prot) == 0 || nrow(met) == 0) stop("no mediators to plot")

prep <- function(d) {
  d %>% mutate(
    y   = rev(seq_len(n())),
    lo1 = b1 - 1.96 * se1, hi1 = b1 + 1.96 * se1,
    or  = exp(b2), lo2 = exp(b2 - 1.96 * se2), hi2 = exp(b2 + 1.96 * se2)
  )
}
prot <- prep(prot)
met  <- prep(met)

# =========================================================
# Style (sizes in pt for a 7.2-in-wide figure)
# =========================================================
fs_body   <- 9      # row labels, P-values
fs_head   <- 9      # column headers
fs_span   <- 9.5    # Step spanners
fs_panel  <- 10     # panel titles
fs_tick   <- 7.5
pt        <- ggplot2::.pt

point_col  <- "#18B7C9"
point_size <- 2.6
ci_lw      <- 0.75
ref_lw     <- 0.5
shade_col  <- "grey93"

format_p <- function(p) {
  vapply(p, function(x) {
    p3 <- signif(x, 3)
    parts <- strsplit(formatC(p3, format = "e", digits = 2), "e")[[1]]
    e <- as.integer(parts[2])
    if (e >= -2) formatC(p3, format = "f", digits = max(0, 3 - 1 - floor(log10(abs(p3)))))
    else sprintf("%s × 10<sup>−%d</sup>", parts[1], -e)
  }, character(1))
}

# x breaks: Step 2 on a log scale (sqrt(2) steps when the range is wide, otherwise pretty breaks)
or_breaks <- function(lim) {
  b <- if (lim[2] / lim[1] > 2) c(0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8) else pretty(lim, n = 4)
  b[b >= lim[1] & b <= lim[2]]
}
or_labels <- function(b) {
  ifelse(abs(b * 10 - round(b * 10)) < 1e-9, formatC(b, format = "f", digits = 1),
         formatC(b, format = "f", digits = 2))
}

pad_lin <- function(v, f = 0.10) { r <- range(v); r + c(-1, 1) * diff(r) * f }
pad_log <- function(v, f = 0.10) exp(pad_lin(log(v), f))

theme_forest <- theme_minimal(base_size = fs_tick, base_family = base_font) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_line(linetype = "dotted", colour = "grey70", linewidth = 0.35),
    axis.title         = element_blank(),
    axis.text.y        = element_blank(),
    axis.text.x        = element_text(size = fs_tick, colour = "grey20"),
    axis.ticks.x       = element_line(colour = "grey40", linewidth = 0.35),
    axis.ticks.length.x = unit(2, "pt"),
    axis.ticks.length.y = unit(0, "pt"),
    plot.margin        = margin(0, 4, 0, 4)
  )
theme_text <- theme_void(base_family = base_font) +
  theme(plot.margin = margin(0, 4, 0, 4), axis.ticks.length = unit(0, "pt"))

# =========================================================
# One panel = 5 plots (label | Step 1 forest | P | Step 2 forest | P)
# =========================================================
make_panel <- function(d) {
  n    <- nrow(d)
  ylim <- c(0.5, n + 0.5)
  shade <- tibble(y = d$y[seq_len(n) %% 2 == 0])   # every second row from the top
  bg_at <- function(xmin) geom_rect(data = shade, aes(xmin = xmin, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
                                    inherit.aes = FALSE, fill = shade_col, colour = NA)
  bg     <- bg_at(-Inf)
  bg_log <- bg_at(0)   # a log axis needs xmin = 0 (log(-Inf) is NaN)
  ys <- scale_y_continuous(limits = ylim, expand = c(0, 0))

  lim1 <- pad_lin(c(d$lo1, d$hi1, 0))
  lim2 <- pad_log(c(d$lo2, d$hi2, 1))

  p_lab <- ggplot(d, aes(y = y)) + bg +
    geom_text(aes(x = 0.06, label = label), hjust = 0, size = fs_body / pt, family = base_font) +
    ys + coord_cartesian(xlim = c(0, 1), clip = "off") + theme_text

  p_s1 <- ggplot(d) + bg +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = ref_lw) +
    geom_errorbarh(aes(y = y, xmin = lo1, xmax = hi1), height = 0, linewidth = ci_lw, colour = point_col) +
    geom_point(aes(x = b1, y = y), shape = 18, size = point_size, colour = point_col) +
    scale_x_continuous(breaks = pretty(lim1, n = 4)) +
    ys + coord_cartesian(xlim = lim1, clip = "off") + theme_forest

  p_s2 <- ggplot(d) + bg_log +
    geom_vline(xintercept = 1, colour = "grey35", linewidth = ref_lw) +
    geom_errorbarh(aes(y = y, xmin = lo2, xmax = hi2), height = 0, linewidth = ci_lw, colour = point_col) +
    geom_point(aes(x = or, y = y), shape = 18, size = point_size, colour = point_col) +
    scale_x_log10(breaks = or_breaks(lim2), labels = or_labels) +
    ys + coord_cartesian(xlim = lim2, clip = "off") + theme_forest

  p_p <- function(q) {
    ggplot(mutate(d, lab = format_p(q)), aes(y = y)) + bg +
      geom_richtext(aes(x = 0.04, label = lab), hjust = 0, size = fs_body / pt, family = base_font,
                    fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
      ys + coord_cartesian(xlim = c(0, 1), clip = "off") + theme_text
  }
  list(p_lab, p_s1, p_p(d$q1), p_s2, p_p(d$q2))
}

# Text strips
text_strip <- function(label, x = 0, hjust = 0, size = fs_head, bold = TRUE, rule = FALSE) {
  g <- ggplot() +
    geom_richtext(aes(x = x, y = if (rule) 0.62 else 0.5, label = label), hjust = hjust,
                  size = size / pt, family = base_font, fontface = if (bold) "bold" else "plain",
                  fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_text
  if (rule) g <- g + annotate("segment", x = 0.02, xend = 0.98, y = 0.12, yend = 0.12,
                              colour = "grey30", linewidth = 0.4)
  g
}
blank <- function() ggplot() + theme_text

head_s1  <- text_strip("Step 1 MR (T2D → mediator)", x = 0.5, hjust = 0.5, size = fs_span, rule = TRUE)
head_s2  <- text_strip("Step 2 MR (mediator → PrCa)", x = 0.5, hjust = 0.5, size = fs_span, rule = TRUE)
sub_b    <- text_strip("β (95% CI)", x = 0.5, hjust = 0.5)
sub_or   <- text_strip("OR (95% CI)", x = 0.5, hjust = 0.5)
sub_p    <- text_strip(paste0("FDR-adjusted ", it("P")), x = 0.04, hjust = 0)
panel_title <- function(letter, title) {
  ggplot() +
    annotate("text", x = 0, y = 0.5, label = letter, hjust = 0, size = 12 / pt, family = base_font, fontface = "bold") +
    annotate("text", x = 0.032, y = 0.5, label = title, hjust = 0, size = fs_panel / pt, family = base_font,
             fontface = "bold") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_text
}
title_A <- panel_title("A", "Plasma proteins (UKB-PPP)")
title_B <- panel_title("B", "Plasma metabolite (CLSA)")

pA <- make_panel(prot)
pB <- make_panel(met)

# =========================================================
# Layout
# =========================================================
fig_w  <- 7.2
lab_w  <- 0.95
p_w    <- 1.05
for_w  <- (fig_w - 0.1 - lab_w - 2 * p_w) / 2
widths <- c(lab_w, for_w, p_w, for_w, p_w)

row_h  <- 0.34                         # inches per mediator row
h_span <- 0.30; h_sub <- 0.24; h_title <- 0.30; h_gap <- 0.04
axis_h <- 0.22                         # tick marks + labels under each panel (outside the panel area)

plots <- c(list(blank(), head_s1, head_s2),
           list(blank(), sub_b, sub_p, sub_or, sub_p),
           list(title_A), pA,
           list(title_B), pB)
design <- c(
  area(1, 1), area(1, 2, 1, 3), area(1, 4, 1, 5),
  area(2, 1), area(2, 2), area(2, 3), area(2, 4), area(2, 5),
  area(3, 1, 3, 5),
  area(4, 1), area(4, 2), area(4, 3), area(4, 4), area(4, 5),
  area(6, 1, 6, 5),
  area(7, 1), area(7, 2), area(7, 3), area(7, 4), area(7, 5)
)
heights <- unit(c(h_span, h_sub, h_title, nrow(prot), h_gap, h_title, nrow(met)),
                c("in", "in", "in", "null", "in", "in", "null"))

fig <- wrap_plots(plots) +
  plot_layout(design = design, widths = widths, heights = heights) &
  theme(plot.background = element_rect(fill = "white", colour = NA))

fig_h <- 0.08 + h_span + h_sub + h_title + nrow(prot) * row_h + axis_h + h_gap + axis_h +
  h_title + nrow(met) * row_h + axis_h + 0.06
# (row 5 holds A's tick labels and the gap; B's tick labels hang below the last row)

dir.create("Figures", showWarnings = FALSE)
ggsave(out_png, fig, width = fig_w, height = fig_h, dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(out_pdf, fig, width = fig_w, height = fig_h, device = cairo_pdf, bg = "white")
cat(sprintf("Saved: %s and .pdf (%.2f x %.2f in)\n", out_png, fig_w, fig_h))
