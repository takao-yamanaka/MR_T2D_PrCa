# =====================================================================================================================
# Supplementary Tables 3-10: instruments and main MR (3, 4), multivariable MR (5), MR-Egger and weighted median (6), MRlap (7),
# Steiger filtering (8), sex heterogeneity (9) and leave-one-ancestry-out meta-analysis (10).
# Inputs: 01_MR/Results, 02_MVMR_BMI/Results, 03_SexHeterogeneity
# Output: Tables/SupplementaryTables_03-10.xlsx (one sheet per table; decimal points of the summary tables are midline)
# (Supplementary Tables 1 and 2 describe the data sets and are not produced by code.)
# =====================================================================================================================

if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "ja_JP.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(meta)
  library(openxlsx)
})

mr_dir   <- "01_MR/Results"
mvmr_dir <- "02_MVMR_BMI/Results"
sex_dir  <- "03_SexHeterogeneity/Sumstats_T2DGGI_IVs"
pops     <- c("EUR", "EAS", "AFR", "AMR")
rd <- function(path) read_tsv(path, show_col_types = FALSE, guess_max = 1e5, na = c("", "NA"))

# =====================================================================================================================
# Formatting
# =====================================================================================================================
mid   <- function(x) gsub("-", "−", gsub(".", "·", x, fixed = TRUE), fixed = TRUE)
num   <- function(x, d) mid(formatC(x, format = "f", digits = d))
super <- function(n) {
  s <- c("⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹")
  paste0(ifelse(n < 0, "⁻", ""), vapply(strsplit(as.character(abs(n)), ""), function(d) paste(s[as.integer(d) + 1], collapse = ""), ""))
}
# Two significant digits; a·b×10⁻ⁿ below 0.001
pval <- function(p) {
  vapply(p, function(x) {
    if (x < 1e-300) return("<1×10⁻³⁰⁰")
    parts <- strsplit(formatC(x, format = "e", digits = 1), "e")[[1]]
    e <- as.integer(parts[2])
    if (e <= -4) paste0(mid(parts[1]), "×10", super(e))
    else num(as.numeric(formatC(x, format = "e", digits = 1)), 1 - e)
  }, character(1))
}
or_ci  <- function(or, lo, hi) sprintf("%s (%s–%s)", num(or, 3), num(lo, 3), num(hi, 3))
b_ci   <- function(b, se) sprintf("%s (%s to %s)", num(b, 3), num(b - 1.96 * se, 3), num(b + 1.96 * se, 3))
est_se <- function(b, se, d) sprintf("%s (%s)", num(b, d), num(se, d))
IVW <- "Inverse variance weighted"

mr     <- map(set_names(pops), ~ rd(file.path(mr_dir, "MR",     paste0(.x, "_T2D_PrCa_MR.txt"))))
hetero <- map(set_names(pops), ~ rd(file.path(mr_dir, "Hetero", paste0(.x, "_T2D_PrCa_Hetero.txt"))))
pleio  <- map(set_names(pops), ~ rd(file.path(mr_dir, "Pleio",  paste0(.x, "_T2D_PrCa_Pleio.txt"))))
harm   <- map(set_names(pops), ~ rd(file.path(mr_dir, "Data",   paste0(.x, "_T2D_PrCa_Data.txt"))))
smry   <- rd(file.path(mr_dir, "MR_Results_Summary.tsv"))
meta_f <- rd(file.path(mr_dir, "MR_MetaAnalysis.tsv"))
get    <- function(pop, m) filter(mr[[pop]], method == m)

wb <- createWorkbook()
add <- function(sheet, title, notes, df, groups = NULL) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, title, startRow = 1)
  writeData(wb, sheet, paste0(seq_along(notes), ". ", notes), startRow = 2)
  r <- length(notes) + 3
  if (!is.null(groups)) {
    for (i in seq_along(groups)) writeData(wb, sheet, names(groups)[i], startRow = r, startCol = groups[[i]])
    r <- r + 1
  }
  writeData(wb, sheet, as.data.frame(t(names(df))), startRow = r, colNames = FALSE)
  writeData(wb, sheet, setNames(as.data.frame(df), paste0("V", seq_along(df))), startRow = r + 1, colNames = FALSE, keepNA = FALSE)
}
or_note <- "ORs are per doubling in the odds of genetic liability to T2D."

# =====================================================================================================================
# ST3 Instruments and harmonisation
# =====================================================================================================================
st3 <- imap_dfr(harm, ~ .x %>% transmute(pop = .y, SNP, effect_allele.exposure, other_allele.exposure, eaf.exposure, beta.exposure,
                                         se.exposure, pval.exposure, eaf.outcome, beta.outcome, se.outcome, pval.outcome, Fstat))
names(st3) <- c("Ancestry group", "SNP", "Effect allele", "Other allele", rep(c("EAF", "β", "SE", "P"), 2), "F-statistic")
add("ST3", "Supplementary Table 3. T2D instruments and harmonisation results for the ancestry-specific MR analysis.",
    c("β and SE are per effect allele, on the log-odds scale of the T2D (exposure) and PrCa (outcome) GWASs. EAF, effect allele frequency.",
      "F-statistic = β²/SE² for the SNP–T2D association."), st3, list("T2D (exposure)" = 5, "PrCa (outcome)" = 9))

# =====================================================================================================================
# ST4 IVW estimates and cross-ancestry meta-analysis
# =====================================================================================================================
st4 <- map_dfr(pops, function(p) {
  m <- get(p, IVW); h <- filter(hetero[[p]], method == IVW)
  tibble(a = p, b = as.character(m$nsnp), c = or_ci(m$or_per_doubling, m$or_lci95_per_doubling, m$or_uci95_per_doubling), d = pval(m$pval),
         e = sprintf("%s (%d)", num(h$Q, 1), as.integer(h$Q_df)), f = pval(h$Q_pval), g = num(h$isquared, 1))
})
ivw <- filter(smry, method == "IVW", population %in% pops)
fit <- metagen(TE = ivw$beta, seTE = ivw$se, studlab = ivw$population, sm = "OR", method.tau = "REML")
mt  <- filter(meta_f, method == "IVW")
stopifnot(abs(fit$TE.random - mt$beta_random) < 1e-10, abs(fit$pval.Q - mt$Q_pval) < 1e-12)
st4 <- bind_rows(st4, tibble(a = "Cross-ancestry meta-analysis", b = "–",
                             c = or_ci(mt$or_per_doubling_random, mt$or_lci95_per_doubling_random, mt$or_uci95_per_doubling_random),
                             d = pval(mt$pval_random), e = sprintf("%s (%d)", num(fit$Q, 1), as.integer(fit$df.Q)), f = pval(mt$Q_pval), g = num(100 * mt$I2, 1)))
names(st4) <- c("Ancestry group", "No. of IVs", "OR (95% CI)", "P", "Cochran's Q (df)", "P for Q", "I² (%)")
add("ST4", "Supplementary Table 4. Ancestry-specific IVW estimates and cross-ancestry meta-analysis for the MR of genetic liability to T2D on PrCa.",
    c(or_note, "Ancestry-specific estimates were obtained with the multiplicative random-effects IVW method, and the cross-ancestry estimate with random-effects meta-analysis (REML).",
      "For the cross-ancestry meta-analysis, Cochran's Q, P for Q and I² describe heterogeneity between ancestry groups (df = number of ancestry groups − 1)."), st4)

# =====================================================================================================================
# ST5 Multivariable MR
# =====================================================================================================================
mv <- rd(file.path(mvmr_dir, "MVMR_IVW_Results.txt"))
st5 <- map_dfr(pops, function(p) map_dfr(c("T2D", "BMI"), function(x) {
  r <- filter(mv, Population == p, Exposure == x); first <- x == "T2D"
  est <- if (first) or_ci(r$or_per_doubling, r$or_lci95_per_doubling, r$or_uci95_per_doubling) else or_ci(r$or, r$or_lci95, r$or_uci95)
  tibble(a = if (first) p else NA, b = if (first) as.character(sum(mv$nsnp[mv$Population == p])) else NA, c = if (first) num(r$lambda, 3) else NA,
         d = x, e = as.character(r$nsnp), f = num(r$Fstat, 1), g = est, h = pval(r$pval),
         i = if (first) sprintf("%s (%d)", num(r$Q, 1), as.integer(r$Q_df)) else NA, j = if (first) pval(r$Q_pval) else NA, k = if (first) num(100 * r$I2, 1) else NA)
}))
names(st5) <- c("Ancestry group", "No. of IVs (total)", "λ", "Exposure", "No. of IVs*", "Conditional F-statistic", "MVMR OR (95% CI)", "P", "Cochran's Q (df)", "P for Q", "I² (%)")
add("ST5", "Supplementary Table 5. Multivariable MR of genetic liability to T2D and genetically predicted BMI on PrCa risk.",
    c("MVMR estimates were obtained with the multivariable IVW method. ORs for T2D are per doubling in the odds of genetic liability to T2D (log OR × ln 2). ORs for BMI are per 1-SD increase in BMI.",
      "*IVs were SNPs associated with T2D or BMI at P < 5×10⁻⁸, LD-clumped jointly (r² < 0·001, 10,000 kb). All IVs were used for both exposures. The per-exposure numbers count the IVs whose smaller P value was for that exposure.",
      "λ is the correlation between the sampling errors of the SNP–T2D and SNP–BMI associations caused by sample overlap. It was estimated with mr.simss::est_lambda from genome-wide SNPs (MAF ≥ 0·01, |z| < 0·5 for both traits). λ was used to build the SNP-specific covariance matrices for the conditional F-statistics and Cochran's Q. It does not affect the IVW estimates.",
      "Cochran's Q df = number of IVs − 2."), st5)

# =====================================================================================================================
# ST6 MR-Egger and weighted median
# =====================================================================================================================
st6 <- map_dfr(pops, function(p) {
  e <- get(p, "MR Egger"); w <- get(p, "Weighted median"); i <- pleio[[p]]
  tibble(a = p, b = as.character(e$nsnp), c = or_ci(e$or_per_doubling, e$or_lci95_per_doubling, e$or_uci95_per_doubling), d = pval(e$pval),
         e = est_se(i$egger_intercept, i$se, 4), f = pval(i$pval), g = or_ci(w$or_per_doubling, w$or_lci95_per_doubling, w$or_uci95_per_doubling), h = pval(w$pval))
})
names(st6) <- c("Ancestry group", "No. of IVs", "MR-Egger OR (95% CI)", "P", "MR-Egger intercept (SE)", "P for intercept", "Weighted-median OR (95% CI)", "P")
add("ST6", "Supplementary Table 6. MR-Egger and weighted-median estimates and MR-Egger intercept tests for the ancestry-specific MR of genetic liability to T2D on PrCa.",
    c(or_note, "The MR-Egger intercept is on the log-odds scale of the SNP–PrCa associations."), st6)

# =====================================================================================================================
# ST7 MRlap
# =====================================================================================================================
ml   <- rd(file.path(mr_dir, "MRlap/Results/all_populations_mr_results.tsv"))
ldsc <- rd(file.path(mr_dir, "MRlap/Results/all_populations_ldsc_results.tsv"))
rg_se <- function(p) {   # LDSC reports the standard error of rg in its log only
  l <- read_lines(file.path(mr_dir, "MRlap/LDSC_log", paste0(p, "_LDSC.log")))
  as.numeric(str_match(str_subset(l, "^Genetic Correlation between"), "\\(([0-9.]+)\\)")[, 2])
}
st7 <- map_dfr(pops, function(p) {
  m <- filter(ml, population == p); l <- filter(ldsc, population == p)
  tibble(a = p, b = as.character(m$m_IVs), c = est_se(l$int_crosstrait, l$int_crosstrait_se, 4), d = est_se(l$rg, rg_se(p), 3),
         e = b_ci(m$observed_beta, m$observed_se), f = pval(m$observed_pval), g = b_ci(m$corrected_beta, m$corrected_se), h = pval(m$corrected_pval), i = pval(m$p_difference))
})
names(st7) <- c("Ancestry group", "No. of IVs", "Cross-trait LDSC intercept (SE)", "rg (SE)", "Uncorrected β (95% CI)", "P", "Corrected β (95% CI)", "P", "P for difference")
add("ST7", "Supplementary Table 7. MRlap correction for sample overlap between the T2D and PrCa GWASs.",
    c("Estimates are on the standardised scale used by MRlap (Z/√N; SD change in PrCa liability per SD change in T2D liability). They are not directly comparable with the ORs from the main IVW analysis.",
      "\"Uncorrected\" is MRlap's observed IVW estimate on the standardised effects.", "The LDSC cross-trait intercept and rg were estimated within MRlap.",
      "P for difference tests the difference between the corrected and uncorrected estimates."), st7)

# =====================================================================================================================
# ST8 Steiger-filtered IVW
# =====================================================================================================================
prev <- c("0.05", "0.1", "0.15")
st8 <- map_dfr(pops, function(p) {
  f <- expand_grid(a = prev, b = prev) %>% pmap_dfr(function(a, b) rd(file.path(mr_dir, "SteigerFiltering/MR", sprintf("%s_T2D_prev%s_PrCa_prev%s_SteigerFilteringMR.txt", p, a, b))))
  stopifnot(nrow(f) == 9, n_distinct(f$nsnp) == 1, n_distinct(signif(f$beta, 10)) == 1, n_distinct(signif(f$se, 10)) == 1)   # identical in all nine combinations
  m <- get(p, IVW); s <- f[1, ]
  tibble(a = p, b = as.character(m$nsnp), c = sprintf("%d (%d)", as.integer(s$nsnp), as.integer(m$nsnp - s$nsnp)),
         d = or_ci(m$or_per_doubling, m$or_lci95_per_doubling, m$or_uci95_per_doubling), e = pval(m$pval),
         f = or_ci(s$or_per_doubling, s$or_lci95_per_doubling, s$or_uci95_per_doubling), g = pval(s$pval))
})
names(st8) <- c("Ancestry group", "No. of IVs before filtering", "No. of IVs after filtering (excluded)", "Unfiltered IVW OR (95% CI)", "P", "Steiger-filtered IVW OR (95% CI)", "P")
add("ST8", "Supplementary Table 8. Steiger-filtered IVW estimates.",
    c(or_note, "Steiger filtering (TwoSampleMR) kept IVs with r²(T2D) > r²(PrCa). No P value threshold was applied.",
      "Assumed prevalences were 5%, 10% and 15% for T2D and for PrCa (nine combinations). The retained IV set was identical in all nine combinations, so a single estimate is shown for each ancestry."), st8)

# =====================================================================================================================
# ST9 Sex-specific effects
# =====================================================================================================================
st9 <- map_dfr(c("EUR", "EAS"), function(p) {
  s <- read_tsv(file.path(sex_dir, paste0(p, "_Male_Female_Meta_Combined.txt")), show_col_types = FALSE, na = c("", "NA"),
                col_types = cols(pval_Meta = col_character()))
  h <- harm[[p]]
  j <- inner_join(h, s, by = "SNP")
  stopifnot(nrow(j) == nrow(h))
  same <- j$EA == j$effect_allele.exposure & j$NEA == j$other_allele.exposure
  swap <- j$EA == j$other_allele.exposure & j$NEA == j$effect_allele.exposure
  stopifnot(all(same | swap))
  sgn <- ifelse(same, 1, -1); ef <- function(x) ifelse(same, x, 1 - x)
  j %>% transmute(pop = p, SNP, effect_allele.exposure, other_allele.exposure, eaf.exposure, beta.exposure, se.exposure, pval.exposure,
                  ef(EAF_Male), sgn * beta_Male, se_Male, pval_Male, ef(EAF_Female), sgn * beta_Female, se_Female, pval_Female,
                  sgn * beta_Meta, se_Meta, pval_Meta, HetISq, HetPVal)
})
# P values below the double-precision range are kept as text (numeric ones are written as numbers)
tiny <- which(as.integer(str_match(st9$pval_Meta, "e-([0-9]+)$")[, 2]) > 300)
p_meta <- suppressWarnings(as.numeric(st9$pval_Meta)); p_meta[tiny] <- NA
st9$pval_Meta <- p_meta
names(st9) <- c("Ancestry group", "SNP", "Effect allele", "Other allele", rep(c("EAF", "β", "SE", "P"), 3), "β", "SE", "P", "I² (%)", "P for Q")
add("ST9", "Supplementary Table 9. Sex-specific effect sizes of the T2D instruments used in the primary (sex-combined) MR analysis and tests for sex heterogeneity.",
    c("Sex-specific effects were meta-analysed, and SNPs were classified as showing significant sex heterogeneity if Cochran's Q test indicated heterogeneity (P for Q < 0·05).",
      "β and SE are per effect allele on the log-odds scale of T2D. EAF, effect allele frequency."), st9,
    list("Sex-combined (T2DGGI)" = 5, "Men" = 9, "Women" = 13, "Meta-analysis of men and women" = 17, "Sex heterogeneity" = 20))
for (i in tiny) writeData(wb, "ST9", "<1×10⁻³⁰⁰", startRow = 6 + i, startCol = 19)   # 4 rows above the header

# =====================================================================================================================
# ST10 Leave-one-ancestry-out
# =====================================================================================================================
loo <- rd(file.path(mr_dir, "MR_LeaveOneAncestryOut.tsv"))
st10 <- loo %>% transmute(a = excluded_population, b = or_ci(or_per_doubling_random, or_lci95_per_doubling_random, or_uci95_per_doubling_random),
                          c = pval(pval_random), d = pval(Q_pval), e = num(I2_pct, 1)) %>%
  bind_rows(tibble(a = "None (all included)", b = or_ci(mt$or_per_doubling_random, mt$or_lci95_per_doubling_random, mt$or_uci95_per_doubling_random),
                   c = pval(mt$pval_random), d = pval(mt$Q_pval), e = num(100 * mt$I2, 1)))
names(st10) <- c("Excluded ancestry group", "OR (95% CI)", "P", "P for Q", "I² (%)")
add("ST10", "Supplementary Table 10. Leave-one-ancestry-out meta-analysis of the MR estimates for genetic liability to T2D on PrCa.",
    c(or_note, "Each row shows the random-effects meta-analysis (REML) of the ancestry-specific IVW estimates after excluding the indicated ancestry group.",
      "P for Q and I² describe heterogeneity between the remaining ancestry groups."), st10)

dir.create("Tables", showWarnings = FALSE)
saveWorkbook(wb, "Tables/SupplementaryTables_03-10.xlsx", overwrite = TRUE)
cat("Saved: Tables/SupplementaryTables_03-10.xlsx\n")
