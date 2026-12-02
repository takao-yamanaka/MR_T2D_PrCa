library(TwoSampleMR)
library(vroom)
library(dplyr)


# MR using the T2DGGI IVs of the main analysis (01_MR/) with exposure effects taken
# from the male-specific T2D GWAS (EUR: DIAMANTE, EAS: AGEN). Two analyses:
#   AllIVs : all T2DGGI IVs used in the main analysis
#   F10IVs : T2DGGI IVs with F > 10 in the male-specific T2D GWAS

# Variable and directory settings
exposure <- "T2D"
outcome <- "PrCa"
populations <- c("EUR", "EAS")

main_data_dir <- "01_MR/Results/Data/"
outcome_dir <- "01_MR/OutcomeData/"
male_gwas_dir <- "Sumstats/T2D_SexStratified/Processed/"

analysis_dir <- "04_MaleOnlyMR/T2DGGI_IVs_MaleEffects/"
exposure_dir <- paste0(analysis_dir, "ExposureData/")
results_dir <- paste0(analysis_dir, "Results/")

analyses <- c("AllIVs", "F10IVs")
subdirs <- c("Data", "MR")

dir.create(exposure_dir, recursive = TRUE, showWarnings = FALSE)
for (analysis in analyses) {
  for (subd in subdirs) {
    dir.create(file.path(results_dir, analysis, subd), recursive = TRUE, showWarnings = FALSE)
  }
}


# For binary exposures, convert MR estimates to represent the change
# in the outcome per doubling of the exposure odds.
add_odds_ratios_per_doubling <- function(dt){
  dt$or <- exp(dt$b)
  dt$or_lci95 <- exp(dt$b - 1.96 * dt$se)
  dt$or_uci95 <- exp(dt$b + 1.96 * dt$se)
  dt$beta_per_doubling <- dt$b * log(2)
  dt$se_per_doubling <- dt$se * log(2)
  dt$or_per_doubling <- exp(dt$beta_per_doubling)
  dt$or_lci95_per_doubling <- exp(dt$beta_per_doubling - 1.96 * dt$se_per_doubling)
  dt$or_uci95_per_doubling <- exp(dt$beta_per_doubling + 1.96 * dt$se_per_doubling)
  return(dt)
}

# Run MR on harmonised data and save the results of one analysis
run_mr <- function(harmonised_dat, analysis, pop) {

  analysis_results_dir <- file.path(results_dir, analysis)
  file_tag <- paste0(pop, "_", exposure, "_", outcome)

  # Save the harmonised data of IVs used in MR analysis
  harmonised_formatted <- harmonised_dat %>%
        filter(mr_keep == TRUE) %>%
        select(SNP, effect_allele.exposure, other_allele.exposure, effect_allele.outcome, other_allele.outcome,
               proxy.outcome, proxy_snp.outcome, proxy_effect_allele.outcome = proxy_a1.outcome, proxy_other_allele.outcome = proxy_a2.outcome,
               eaf.exposure, beta.exposure, se.exposure, pval.exposure,
               eaf.outcome, beta.outcome, se.outcome, pval.outcome, Fstat)

  write.table(harmonised_formatted,
              file = file.path(analysis_results_dir, "Data", paste0(file_tag, "_Data.txt")),
              sep='\t', quote=F, row.names=F)


  # Perform MR analysis
  MR <- mr(harmonised_dat, method_list=c("mr_ivw") )
  OR <- add_odds_ratios_per_doubling(MR)

  # Save the MR results
  OR_formatted <- OR %>%
    select(exposure, outcome, method, nsnp,
           beta = b, se, beta_per_doubling, se_per_doubling,
           or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)

  write.table(OR_formatted,
              file = file.path(analysis_results_dir, "MR", paste0(file_tag, "_MR.txt")),
              sep='\t', quote=F, row.names=F)
}


# ============
# Perform MR #
# ============
for (pop in populations) {

  # T2DGGI IVs used in the main analysis
  main_ivs <- vroom(paste0(main_data_dir, pop, "_", exposure, "_", outcome, "_Data.txt"),
                    show_col_types = FALSE)$SNP

  # Male-specific effects of the T2DGGI IVs
  exposure_file <- paste0(exposure_dir, pop, "_", exposure, "_ExposureData.txt")

  vroom(paste0(male_gwas_dir, pop, "_Male_T2DGWAS_processed.txt.gz"), show_col_types = FALSE) %>%
    filter(SNP %in% main_ivs) %>%
    write.table(file = exposure_file, sep='\t', quote=F, row.names=F)

  outcome_file  <- paste0(outcome_dir, outcome, "_OutcomeData_withProxy_", pop, "_", exposure, "IVs.txt")

  # Exposure data
  exposure_dat <- read_exposure_data(filename = exposure_file,
                                     sep = "\t",
                                     snp_col = "SNP",
                                     beta_col = "beta",
                                     se_col = "se",
                                     effect_allele_col = "EA",
                                     other_allele_col = "NEA",
                                     eaf_col = "EAF",
                                     pval_col = "pval")

  exposure_dat$exposure <- exposure
  exposure_dat$id.exposure <- exposure

  # Outcome data
  outcome_dat <- vroom(outcome_file,
                       col_types = cols(
                         effect_allele.outcome = col_character(),
                         other_allele.outcome = col_character(),
                         proxy_snp.outcome = col_character(),
                         target_a1.outcome = col_character(),
                         target_a2.outcome = col_character(),
                         proxy_a1.outcome = col_character(),
                         proxy_a2.outcome = col_character(),
                         proxy_r2.outcome = col_double()
                       ))

  outcome_dat$outcome <- outcome
  outcome_dat$id.outcome <- outcome

  # Harmonise data
  harmonised_dat <- harmonise_data(exposure_dat, outcome_dat) %>%
    mutate(Fstat = (beta.exposure / se.exposure)^2)

  run_mr(harmonised_dat, "AllIVs", pop)
  run_mr(harmonised_dat %>% filter(Fstat > 10), "F10IVs", pop)

  cat(pop, ": main-analysis IVs =", length(main_ivs),
      ", found in male GWAS =", nrow(exposure_dat),
      ", mr_keep =", sum(harmonised_dat$mr_keep),
      ", mr_keep with F > 10 =", sum(harmonised_dat$mr_keep & harmonised_dat$Fstat > 10), "\n")
}
