# =====================================================================================================================
# Supplementary Tables 11-16: two-step MR results of every candidate mediator (11-13, 15) and colocalisation of the candidate
# proteins (14) and metabolites (16).
# Step 1 estimates, q values and pass/fail flags come from each pipeline's TwoStepMR_Summary, Step 2 estimates from the
# per-trait Step 2 summaries. The script stops if the two sources disagree, or if the candidate mediators differ from the
# pipelines' own *_NegativeMediationEffect_* files.
# Output: Tables/SupplementaryTables_11-16.xlsx
# =====================================================================================================================

# Rscript inherits the shell locale, which may be plain "C"; the headers contain β, ², ≥ and ×
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "ja_JP.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(openxlsx)
})

out_file <- "Tables/SupplementaryTables_11-16.xlsx"
dir.create(dirname(out_file), showWarnings = FALSE)

cm_dir <- "08_TwoStepMR_CardioMetabolic"
sh_dir <- "09_TwoStepMR_SexHormones"
pr_dir <- "10_TwoStepMR_Proteins"
mt_dir <- "11_TwoStepMR_Metabolites"
pqtl_gwas_dir <- Sys.getenv("PROTEIN_GWAS_DIR", "Sumstats/Proteome/UKBPPP_combined/Processed")   # only read to locate the lead cis-pQTL
mhc <- c(28510120, 33480577)                                         # GRCh38, as in the coloc scripts

rd <- function(path) read_tsv(path, show_col_types = FALSE, guess_max = 1e5, na = c("", "NA"))

check_same <- function(a, b, what) {
  i <- !is.na(a)
  if (any(is.na(b[i])) || any(abs(a[i] - b[i]) > 1e-10)) stop(what, ": the two result files disagree")
}


# =====================================================================================================================
# Labels
# =====================================================================================================================
pop_order  <- c("EUR", "EAS", "AFR", "AMR")
pop_labels <- c(EUR = "European (EUR)", EAS = "East Asian (EAS)", AFR = "African (AFR)", AMR = "Admixed American (AMR)")

category_order  <- c("anthropometric", "adipose_volume", "glycemic", "lipids", "liver", "blood_pressure", "biomarkers",
                     "sex_hormones")
category_labels <- c(anthropometric = "Anthropometric", adipose_volume = "Adiposity", glycemic = "Glycemic",
                     lipids = "Lipids", liver = "Liver", blood_pressure = "Blood pressure",
                     biomarkers = "Other biomarkers", sex_hormones = "Sex hormone-related")

trait_labels <- c(
  abdominal_subcutaneous_adipose_tissue_volume = "Abdominal subcutaneous adipose tissue volume",
  body_fat_percentage = "Body fat percentage",
  gluteofemoral_adipose_tissue_volume = "Gluteofemoral adipose tissue volume",
  trunk_fat_percentage = "Trunk fat percentage",
  visceral_adipose_tissue_volume = "Visceral adipose tissue volume",
  basal_metabolic_rate = "Basal metabolic rate",
  birth_weight = "Birth weight",
  body_mass_index = "Body mass index",
  hip_circumference = "Hip circumference",
  waist_circumference = "Waist circumference",
  waist_hip_ratio = "Waist-to-hip ratio",
  C_reactive_protein = "C-reactive protein",
  apolipoprotein_A = "Apolipoprotein A",
  apolipoprotein_B = "Apolipoprotein B",
  insulin_like_growth_factor_1 = "Insulin-like growth factor 1",
  diastolic_blood_pressure = "Diastolic blood pressure",
  pulse_pressure = "Pulse pressure",
  systolic_blood_pressure = "Systolic blood pressure",
  fasting_glucose_adj_BMI = "Fasting glucose (BMI-adjusted)",
  fasting_insulin_adj_BMI = "Fasting insulin (BMI-adjusted)",
  glycated_hemoglobin = "Glycated haemoglobin (HbA1c)",
  insulin_fold_change_during_OGTT = "Insulin fold change during OGTT",
  modified_stumvoll_insulin_sensitivity_index = "Modified Stumvoll insulin sensitivity index",
  proinsulin = "Proinsulin",
  two_hour_glucose_adj_BMI = "2-h glucose (BMI-adjusted)",
  HDL_cholesterol = "HDL cholesterol",
  LDL_cholesterol = "LDL cholesterol",
  non_HDL_cholesterol = "Non-HDL cholesterol",
  total_cholesterol = "Total cholesterol",
  triglycerides = "Triglycerides",
  alanine_aminotransferase = "Alanine aminotransferase",
  alkaline_phosphatase = "Alkaline phosphatase",
  aspartate_aminotransferase = "Aspartate aminotransferase",
  direct_bilirubin = "Direct bilirubin",
  gamma_glutamyltransferase = "Gamma-glutamyltransferase",
  liver_fat_percentage = "Liver fat percentage",
  total_bilirubin = "Total bilirubin",
  total_testosterone = "Total testosterone",
  bioavailable_testosterone = "Bioavailable testosterone",
  SHBG = "Sex hormone-binding globulin",
  estradiol = "Oestradiol"
)

relabel <- function(x, labels, what) {
  missing <- setdiff(unique(x), names(labels))
  if (length(missing) > 0) stop("No ", what, " label for: ", paste(missing, collapse = ", "))
  unname(labels[x])
}


# =====================================================================================================================
# Step 1 / Step 2 outcome text, shared by all trait groups
# =====================================================================================================================
failure_reasons <- function(het, pleio, steiger_sig) {
  r <- pmap_chr(list(het, pleio, steiger_sig), function(h, p, s) {
    v <- c(if (isTRUE(h == "Fail")) "I² > 50%",
           if (isTRUE(p == "Fail")) "MR-Egger intercept P < 0·05",
           if (!isTRUE(s == "FDR")) "Steiger-filtered estimate not FDR-significant")
    if (length(v) == 0) "sensitivity criteria" else paste(v, collapse = "; ")
  })
  paste0("Failed: ", r)
}

add_outcomes <- function(d) {
  d <- d %>%
    mutate(
      s1_outcome = case_when(
        is.na(s1_beta)    ~ "No estimate",
        s1_sig != "FDR"   ~ "Not significant (q ≥ 0·05)",
        s1_sens == "Pass" ~ "Passed",
        TRUE              ~ failure_reasons(s1_het, s1_pleio, s1_st_sig)
      ),
      s2_tested = !is.na(s2_sig),
      s2_n = if_else(is.na(s2_beta), 0, as.numeric(s2_n)),
      s2_method = case_when(is.na(s2_beta) ~ "–", s2_n == 1 ~ "Wald ratio", TRUE ~ "IVW"),
      s2_or = exp(s2_beta),
      s2_or_lci = exp(s2_beta - qnorm(0.975) * s2_se),
      s2_or_uci = exp(s2_beta + qnorm(0.975) * s2_se),
      s2_outcome = case_when(
        is.na(s2_beta)         ~ "Not estimable (no Step 2 IVs)",
        s1_outcome != "Passed" ~ "Exploratory only (Step 1 not passed)",
        s2_sig != "FDR"        ~ "Not significant (q ≥ 0·05)",
        s2_sens == "Pass"      ~ "Passed",
        TRUE                   ~ failure_reasons(s2_het, s2_pleio, s2_st_sig)
      ),
      indirect = if_else(s1_outcome == "Passed" & s2_outcome == "Passed",
                         if_else(s1_beta * s2_beta < 0, "Negative", "Positive"), NA_character_),
      candidate = if_else(indirect %in% "Negative", "Yes", "No")
    )
  # Step 2 was tested exactly for the Step 1 passers that have instruments
  if (any(d$s2_tested & d$s1_outcome != "Passed")) stop("Step 2 tested for a trait that did not pass Step 1")
  if (any(!d$s2_tested & d$s1_outcome == "Passed" & !is.na(d$s2_beta))) stop("Step 1 passer with Step 2 IVs not tested")
  d
}

check_candidates <- function(d, key, files) {
  expected <- map(files, rd) %>% bind_rows()
  expected_keys <- if (nrow(expected) == 0) character(0) else do.call(paste, expected[key])
  got <- do.call(paste, d[d$candidate == "Yes", key])
  if (!setequal(expected_keys, got)) stop("Candidate mediators differ from ", paste(files, collapse = ", "))
}


# =====================================================================================================================
# Builders
# =====================================================================================================================
# Cardiometabolic and sex hormone-related traits: population / category / trait keys.
build_pop_group <- function(dir, summary_files, samplesize_file) {
  s <- map(summary_files, rd) %>% bind_rows()
  prefixes <- rd(samplesize_file) %>% select(population, category, trait, filename_prefix)
  st2 <- rd(file.path(dir, "MR_Results_Summary/Step2MR_Results.tsv")) %>%
    transmute(population, category, trait,
              s2_n = n_IVs,
              s2_beta = coalesce(IVW_beta, Wald_ratio_beta),
              s2_se = coalesce(IVW_se, Wald_ratio_se),
              s2_p = coalesce(IVW_pval, Wald_ratio_pval),
              s2_i2 = isquared, s2_egger_p = Egger_intercept_pval,
              s2_st_n = n_IVs_after_Steiger_filtering, s2_st_beta = Steiger_beta, s2_st_p = Steiger_pval)
  d <- s %>%
    transmute(population, category, trait,
              s1_n = Step1MR_n_IVs, s1_beta = Step1MR_beta_per_doubling, s1_se = Step1MR_se_per_doubling,
              s1_p = Step1MR_pval, s1_q = Step1MR_FDR_qval, s1_i2 = Step1MR_I2,
              s1_egger_p = Step1MR_Egger_intercept_pval,
              s1_st_n = Step1MR_n_IVs_after_Steiger_filtering, s1_st_beta = Step1MR_Steiger_beta_per_doubling,
              s1_st_p = Step1MR_Steiger_pval, s1_st_q = Step1MR_Steiger_FDR_qval,
              s1_sig = Step1MR_Significance, s1_het = Step1MR_heterogeneity_test,
              s1_pleio = Step1MR_pleiotropy_test, s1_st_sig = Step1MR_Steiger_Significance,
              s1_sens = Step1MR_sensitivity_test,
              chk_s2_beta = Step2MR_beta, s2_q = Step2MR_FDR_qval, s2_sig = Step2MR_Significance,
              s2_het = Step2MR_heterogeneity_test, s2_pleio = Step2MR_pleiotropy_test,
              s2_st_q = Step2MR_Steiger_FDR_qval, s2_st_sig = Step2MR_Steiger_Significance,
              s2_sens = Step2MR_sensitivity_test) %>%
    left_join(st2, by = c("population", "category", "trait"), relationship = "one-to-one")
  check_same(d$chk_s2_beta, d$s2_beta, paste(dir, "Step 2 beta"))
  d %>%
    select(-chk_s2_beta) %>%
    add_outcomes() %>%
    mutate(Ancestry = factor(population, pop_order),
           cat_order = factor(category, category_order),
           Category = relabel(category, category_labels, "category"),
           Trait = relabel(trait, trait_labels, "trait")) %>%
    arrange(Ancestry, cat_order, Trait) %>%
    mutate(Ancestry = unname(pop_labels[as.character(Ancestry)]))
}

cardio <- build_pop_group(cm_dir, file.path(cm_dir, "TwoStepMR_Results", paste0(pop_order, "_TwoStepMR_Summary.tsv")),
                          file.path(cm_dir, "CardioMetabolic_GWAS_Samplesize.txt"))
check_candidates(cardio, c("population", "category", "trait"),
                 file.path(cm_dir, "TwoStepMR_Results", paste0(pop_order, "_TwoStepMR_NegativeMediationEffect_Mediators.tsv")))

sexhorm <- build_pop_group(sh_dir, file.path(sh_dir, "TwoStepMR_Results/TwoStepMR_Summary.tsv"),
                           "09_TwoStepMR_SexHormones/SexHormones_GWAS_Samplesize.txt")
check_candidates(sexhorm, c("population", "category", "trait"),
                 file.path(sh_dir, "TwoStepMR_Results/TwoStepMR_NegativeMediationEffect_Mediators.tsv"))


# Plasma proteins (UKB-PPP)
build_proteins <- function() {
  s  <- rd(file.path(pr_dir, "TwoStepMR_Results/TwoStepMR_Summary.tsv"))
  c2 <- rd(file.path(pr_dir, "MR_Results_Summary/Step2MR_Results.tsv"))
  uniprot <- rd("10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_ProteinList.tsv") %>% select(ProteinID, UniProt)
  d <- s %>%
    transmute(ProteinID, gene, protein = olink_protein,
              s1_n = Step1MR_n_IVs, s1_beta = Step1MR_beta_per_doubling, s1_se = Step1MR_se_per_doubling,
              s1_p = Step1MR_pval, s1_q = Step1MR_FDR_qval, s1_i2 = Step1MR_I2,
              s1_egger_p = Step1MR_Egger_intercept_pval,
              s1_st_n = Step1MR_Steiger_n_IVs, s1_st_beta = Step1MR_Steiger_beta_per_doubling,
              s1_st_p = Step1MR_Steiger_pval, s1_st_q = Step1MR_Steiger_FDR_qval,
              s1_sig = Step1MR_Significance, s1_het = Step1MR_heterogeneity_test,
              s1_pleio = Step1MR_pleiotropy_test, s1_st_sig = Step1MR_Steiger_Significance,
              s1_sens = Step1MR_sensitivity_test,
              chk_s2_beta = Step2MR_beta, s2_q = Step2MR_FDR_qval, s2_sig = Step2MR_Significance,
              s2_het = Step2MR_heterogeneity_test, s2_pleio = Step2MR_pleiotropy_test,
              s2_st_q = Step2MR_Steiger_FDR_qval, s2_st_sig = Step2MR_Steiger_Significance,
              s2_sens = Step2MR_sensitivity_test) %>%
    # Step 1 sensitivity statistics are shown for the FDR-significant proteins (the ones tested at this step)
    mutate(across(c(s1_i2, s1_egger_p, s1_st_beta, s1_st_p), ~ replace(.x, s1_sig != "FDR", NA))) %>%
    left_join(c2 %>% transmute(ProteinID = ID, s2_n = n_IVs,
                               s2_beta = coalesce(IVW_beta, Wald_ratio_beta),
                               s2_se = coalesce(IVW_se, Wald_ratio_se),
                               s2_p = coalesce(IVW_pval, Wald_ratio_pval),
                               s2_i2 = isquared, s2_egger_p = Egger_intercept_pval,
                               s2_st_n = n_IVs_after_Steiger_filtering, s2_st_beta = Steiger_beta,
                               s2_st_p = Steiger_pval),
              by = "ProteinID", relationship = "one-to-one") %>%
    left_join(uniprot, by = "ProteinID", relationship = "one-to-one")
  check_same(d$chk_s2_beta, d$s2_beta, "Protein Step 2 beta")
  d %>% select(-chk_s2_beta) %>% add_outcomes() %>% arrange(gene, ProteinID)
}
proteins <- build_proteins()
check_candidates(proteins, "ProteinID",
                 file.path(pr_dir, "TwoStepMR_Results/TwoStepMR_NegativeMediationEffect_Proteins.tsv"))


# Plasma metabolites (CLSA)
build_metabolites <- function() {
  s  <- rd(file.path(mt_dir, "TwoStepMR_Results/TwoStepMR_Summary.tsv"))
  c2 <- rd(file.path(mt_dir, "MR_Results_Summary/Step2MR_Results.tsv"))
  n  <- rd(file.path(mt_dir, "ReferenceData/CLSA_MetaboliteList.tsv")) %>% select(CLSA_GCST, N_CLSA)
  d <- s %>%
    transmute(CLSA_GCST, Metabolon_ID, metabolite = Metabolite,
              s1_n = Step1MR_n_IVs, s1_beta = Step1MR_beta_per_doubling, s1_se = Step1MR_se_per_doubling,
              s1_p = Step1MR_pval, s1_q = Step1MR_FDR_qval, s1_i2 = Step1MR_I2,
              s1_egger_p = Step1MR_Egger_intercept_pval,
              s1_st_n = Step1MR_Steiger_n_IVs, s1_st_beta = Step1MR_Steiger_beta_per_doubling,
              s1_st_p = Step1MR_Steiger_pval, s1_st_q = Step1MR_Steiger_FDR_qval,
              s1_sig = Step1MR_Significance, s1_het = Step1MR_heterogeneity_test,
              s1_pleio = Step1MR_pleiotropy_test, s1_st_sig = Step1MR_Steiger_Significance,
              s1_sens = Step1MR_sensitivity_test,
              chk_s2_beta = Step2MR_beta, s2_q = Step2MR_FDR_qval, s2_sig = Step2MR_Significance,
              s2_het = Step2MR_heterogeneity_test, s2_pleio = Step2MR_pleiotropy_test,
              s2_st_q = Step2MR_Steiger_FDR_qval, s2_st_sig = Step2MR_Steiger_Significance,
              s2_sens = Step2MR_sensitivity_test) %>%
    left_join(c2 %>% transmute(CLSA_GCST = ID, s2_n = n_IVs,
                               s2_beta = coalesce(IVW_beta, Wald_ratio_beta),
                               s2_se = coalesce(IVW_se, Wald_ratio_se),
                               s2_p = coalesce(IVW_pval, Wald_ratio_pval),
                               s2_i2 = isquared, s2_egger_p = Egger_intercept_pval,
                               s2_st_n = n_IVs_after_Steiger_filtering, s2_st_beta = Steiger_beta,
                               s2_st_p = Steiger_pval),
              by = "CLSA_GCST", relationship = "one-to-one") %>%
    left_join(n, by = "CLSA_GCST", relationship = "one-to-one")
  check_same(d$chk_s2_beta, d$s2_beta, "Metabolite Step 2 beta")
  d %>% select(-chk_s2_beta) %>% add_outcomes() %>% arrange(str_to_lower(metabolite))
}
metabolites <- build_metabolites()
check_candidates(metabolites, "CLSA_GCST",
                 file.path(mt_dir, "TwoStepMR_Results/TwoStepMR_NegativeMediationEffect_Metabolites.tsv"))


# =====================================================================================================================
# Colocalization: proteins
# =====================================================================================================================
coloc_pr <- rd(file.path(pr_dir, "Colocalization/Results/ColocalizationAnalysis_Summary_All_Proteins.txt"))
names(coloc_pr) <- str_remove(names(coloc_pr), "^coloc_")

# SuSiE credible-set counts and failures are only in the log. Each region is opened by two identical PLINK
# "--extract: <n> variants" lines; n equals coloc.abf's nsnps, which identifies the protein.
coloc_log <- tibble(line = read_lines(file.path(pr_dir, "logs/09_Colocalization.log"))) %>%
  filter(str_detect(line, "^--extract: \\d+ variants|^Number of credible sets in (pQTL|PrCa): |^SuSiE failed for ")) %>%
  filter(!(str_detect(line, "^--extract") & line == lag(line, default = ""))) %>%
  mutate(region = cumsum(str_detect(line, "^--extract"))) %>%
  group_by(region) %>%
  summarise(
    nsnps = as.integer(str_match(first(line), "^--extract: (\\d+)")[, 2]),
    ncs_protein = as.integer(str_match(line, "credible sets in pQTL: (\\d+)")[, 2]) %>% na.omit() %>% first(),
    ncs_prca = as.integer(str_match(line, "credible sets in PrCa: (\\d+)")[, 2]) %>% na.omit() %>% first(),
    susie_error = str_match(line, "^SuSiE failed for \\S+: (.*)$")[, 2] %>% na.omit() %>% first(),
    .groups = "drop"
  )
if (anyDuplicated(coloc_log$nsnps) || !all(coloc_pr$nsnps %in% coloc_log$nsnps)) {
  stop("Cannot match the colocalization log to the proteins by number of SNPs")
}

# Lead cis-pQTL (strongest association within the cis region, MAF > 0·01, MHC excluded), the centre of the region
cis_regions <- read_tsv("10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_CisRegions.tsv",
                        col_types = cols(ProteinID = "c", Chromosome = "c", .default = "d"))
lead_pqtl <- map(coloc_pr$ProteinID, function(id) {
  r <- filter(cis_regions, ProteinID == id)
  g <- read_tsv(file.path(pqtl_gwas_dir, paste0(id, ".txt.gz")),
                col_select = c(SNP, chr, pos, EAF, MLOG10P),
                col_types = cols(SNP = "c", chr = "c", .default = "d"), progress = FALSE)
  lead <- g %>%
    filter(chr == r$Chromosome, pos >= r$Cis_Start, pos <= r$Cis_End,
           !(chr == "6" & pos >= mhc[1] & pos <= mhc[2]), pmin(EAF, 1 - EAF) > 0.01) %>%
    filter(MLOG10P == max(MLOG10P, na.rm = TRUE)) %>%
    slice(1)
  # every harmonised SNP used by coloc must lie within ±500 kb of this lead variant
  h <- rd(file.path(pr_dir, "Colocalization/HarmonisedData", paste0(id, "_HarmonisedData.txt")))
  if (any(abs(h$pos - lead$pos) > 5e5)) stop("Harmonised SNPs of ", id, " fall outside lead ± 500 kb")
  tibble(ProteinID = id, chr = lead$chr, lead_snp = lead$SNP, lead_pos = lead$pos)
}) %>% bind_rows()

coloc_proteins <- coloc_pr %>%
  left_join(coloc_log, by = "nsnps", relationship = "one-to-one") %>%
  left_join(lead_pqtl, by = "ProteinID", relationship = "one-to-one") %>%
  mutate(
    susie_used = !is.na(SuSiE_PP.H4.abf),
    method = if_else(susie_used, "coloc.susie", "coloc.abf"),
    pp_h4 = if_else(susie_used, SuSiE_PP.H4.abf, PP.H4.abf),
    supported = if_else(pp_h4 >= 0.8, "Yes", "No"),
    note = case_when(
      susie_used ~ NA_character_,
      str_detect(susie_error, "did not converge") ~ "SuSiE did not converge within 100 iterations; coloc.abf used",
      ncs_prca == 0 ~ "SuSiE found no PrCa credible set; coloc.abf used",
      TRUE ~ "SuSiE unavailable; coloc.abf used"
    ),
    win_start = pmax(lead_pos - 5e5, 1), win_end = lead_pos + 5e5
  ) %>%
  arrange(gene)

proteins <- proteins %>%
  left_join(coloc_proteins %>% select(ProteinID, coloc_pp_h4 = pp_h4, coloc_method = method, coloc_supported = supported),
            by = "ProteinID", relationship = "one-to-one") %>%
  mutate(prioritized = if_else(candidate == "Yes", coalesce(coloc_supported, "No"), "No"))


# =====================================================================================================================
# Colocalization: metabolites (one row per Step 2 IV window)
# =====================================================================================================================
coloc_metabolites <- list.files(file.path(mt_dir, "Colocalization/Results"),
                                pattern = "_perIV_colocalization_results\\.txt$", full.names = TRUE) %>%
  map(rd) %>%
  bind_rows() %>%
  left_join(metabolites %>% select(CLSA_GCST, Metabolon_ID), by = c("metabolite_id" = "CLSA_GCST")) %>%
  mutate(
    win_start = pmax(iv_pos - 5e5, 1), win_end = iv_pos + 5e5,
    supported = if_else(colocalized_window, "Yes", "No"),
    method = if_else(final_method == "coloc_susie", "coloc.susie", "coloc.abf"),
    note = case_when(
      susie_used ~ NA_character_,
      ncs_PrCa == 0 ~ "SuSiE found no PrCa credible set; coloc.abf used",
      ncs_metabolite == 0 ~ "SuSiE found no metabolite credible set; coloc.abf used",
      TRUE ~ "SuSiE unavailable; coloc.abf used"
    )
  )

metabolites <- metabolites %>%
  left_join(coloc_metabolites %>%
              group_by(metabolite_id) %>%
              summarise(coloc_pp_h4 = max(final_PP.H4, na.rm = TRUE), coloc_supported = if_else(any(colocalized_window), "Yes", "No")),
            by = c("CLSA_GCST" = "metabolite_id"), relationship = "one-to-one")


# =====================================================================================================================
# Display tables
# =====================================================================================================================
step_cols <- function(d) {
  d %>% transmute(
    s1_n, s1_beta, s1_se, s1_p, s1_q, s1_i2 = 100 * s1_i2, s1_egger_p, s1_st_n, s1_st_beta, s1_st_p, s1_st_q, s1_outcome,
    s2_n, s2_method, s2_beta, s2_se, s2_or, s2_or_lci, s2_or_uci, s2_p, s2_q, s2_i2 = 100 * s2_i2, s2_egger_p,
    s2_st_n, s2_st_beta, s2_st_p, s2_st_q, s2_outcome, indirect, candidate
  )
}
step_headers <- c(
  "No. of IVs", "β per doubling of T2D odds", "SE", "P", "FDR q", "I² (%)", "MR-Egger intercept P",
  "Steiger: no. of IVs", "Steiger: β", "Steiger: P", "Steiger: FDR q", "Step 1 result",
  "No. of IVs", "Method", "β (log OR)", "SE", "OR", "OR 95% CI, lower", "OR 95% CI, upper", "P", "FDR q", "I² (%)",
  "MR-Egger intercept P", "Steiger: no. of IVs", "Steiger: β", "Steiger: P", "Steiger: FDR q", "Step 2 result",
  "Indirect effect direction", "Candidate mediator"
)
step_types <- c("int", "num", "num", "p", "p", "pct", "p", "int", "num", "p", "p", "text",
                "int", "text", "num", "num", "or", "or", "or", "p", "p", "pct", "p", "int", "num", "p", "p", "text",
                "text", "text")
step_groups <- c("Step 1: T2D → mediator" = 12, "Step 2: mediator → PrCa" = 16, "Two-step MR" = 2)

notes_common <- c(
  "Step 1 estimates (T2D → mediator) are IVW estimates per doubling in the odds of genetic liability to T2D, in the units of the mediator GWAS. Step 2 estimates (mediator → PrCa) are log ORs and ORs for PrCa per unit increase in the mediator (IVW for ≥2 IVs, Wald ratio for 1 IV).",
  "Sensitivity criteria in each step: I² ≤ 50%, MR-Egger intercept P ≥ 0·05, and an FDR-significant Steiger-filtered IVW estimate. A criterion that could not be computed (I² with 1 IV, MR-Egger intercept with <3 IVs) was treated as met.",
  "Step 2 estimates are listed for every trait with instruments, including traits that did not pass Step 1. For these traits, the Step 2 estimates are exploratory: P values are nominal (not FDR-adjusted), the Step 2 q values are left blank, and the Step 2 result is shown as \"Exploratory only (Step 1 not passed)\". Traits with no Step 2 instruments are shown with 0 IVs and \"Not estimable (no Step 2 IVs)\".",
  "Candidate mediator: passed Step 1 and Step 2, with β(Step 1) × β(Step 2) < 0, i.e. an indirect effect towards lower PrCa risk."
)
fdr_note <- function(scope) paste0(
  "FDR q values (Benjamini–Hochberg) were computed ", scope, ": Step 1 across all traits, and Step 2 across the traits that passed Step 1. Steiger q values were computed among the FDR-significant traits of each step."
)

tab_cardio <- bind_cols(cardio %>% select(Ancestry, Category, Trait), step_cols(cardio))
tab_sexhorm <- bind_cols(sexhorm %>% select(Ancestry, Trait), step_cols(sexhorm))
tab_proteins <- bind_cols(
  proteins %>% select(ProteinID, gene, protein, UniProt),
  step_cols(proteins),
  proteins %>% select(coloc_pp_h4, coloc_method, coloc_supported, prioritized)
)
tab_metabolites <- bind_cols(
  metabolites %>% select(metabolite, Metabolon_ID, CLSA_GCST, N_CLSA),
  step_cols(metabolites),
  metabolites %>% select(coloc_pp_h4, coloc_supported)
)

tab_coloc_proteins <- coloc_proteins %>%
  transmute(ProteinID, gene, protein = olink_protein, chr, lead_snp, lead_pos, win_start, win_end, nsnps,
            PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf,
            ncs_protein, ncs_prca, SuSiE_pQTL_hit, SuSiE_PrCa_hit,
            SuSiE_PP.H0.abf, SuSiE_PP.H1.abf, SuSiE_PP.H2.abf, SuSiE_PP.H3.abf, SuSiE_PP.H4.abf,
            method, pp_h4, supported, note)
tab_coloc_metabolites <- coloc_metabolites %>%
  transmute(metabolite_name, Metabolon_ID, metabolite_id, iv_chr, iv_snp, iv_pos, win_start, win_end, coloc_nsnps,
            coloc_PP.H0.abf, coloc_PP.H1.abf, coloc_PP.H2.abf, coloc_PP.H3.abf, coloc_PP.H4.abf,
            ncs_metabolite, ncs_PrCa, susie_metabolite_hit, susie_PrCa_hit,
            susie_PP.H0.abf, susie_PP.H1.abf, susie_PP.H2.abf, susie_PP.H3.abf, susie_PP.H4.abf,
            method, final_PP.H4, supported, note)

coloc_pp_headers <- c("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4")
coloc_tail_headers <- c("Method used", "PP.H4 used", "Colocalisation supported (PP.H4 ≥ 0·8)", "Note")
coloc_types <- c(rep("text", 3), "text", "text", "int", "int", "int", "int", rep("pp", 5), "int", "int", "text", "text",
                 rep("pp", 5), "text", "pp", "text", "text")
coloc_groups <- c(" " = 3, "Region (GRCh38)" = 6, "coloc.abf" = 5, "coloc.susie (credible-set pair with the highest PP.H4)" = 9,
                  "Result" = 4)
coloc_hypotheses <- "H0: no association; H1: association with the mediator only; H2: association with PrCa only; H3: both traits, distinct causal variants; H4: both traits, a shared causal variant."
coloc_method_note <- "coloc.abf used default priors (p1 = p2 = 1×10⁻⁴, p12 = 1×10⁻⁵). coloc.susie (SuSiE, up to 100 iterations) was run on the same region, and the credible-set pair with the highest PP.H4 is shown. PP.H4 from coloc.susie was used when available, otherwise PP.H4 from coloc.abf; PP.H4 ≥ 0·8 was taken as support for colocalisation."


# =====================================================================================================================
# Workbook
# =====================================================================================================================
wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Arial")

st <- list(
  title  = createStyle(fontName = "Arial", fontSize = 12, textDecoration = "bold"),
  note   = createStyle(fontName = "Arial", fontSize = 9, fontColour = "#404040"),
  group  = createStyle(fontName = "Arial", textDecoration = "bold", halign = "center", valign = "center",
                       border = "TopBottom", fgFill = "#E7E6E6"),
  header = createStyle(fontName = "Arial", textDecoration = "bold", halign = "center", valign = "center",
                       wrapText = TRUE, border = "bottom", fgFill = "#E7E6E6"),
  text   = createStyle(halign = "left"),
  int    = createStyle(numFmt = "0", halign = "center"),
  num    = createStyle(numFmt = "0.0000"),
  p      = createStyle(numFmt = "[<0.001]0.00E+00;[>=0.001]0.000"),
  pct    = createStyle(numFmt = "0.0"),
  or     = createStyle(numFmt = "0.000"),
  pp     = createStyle(numFmt = "0.000")
)
widths <- c(text = 14, int = 9, num = 10, p = 10, pct = 8, or = 9, pp = 8)

add_table_sheet <- function(sheet, title, notes, df, headers, types, groups, id_widths, freeze_cols,
                            wide_text = character(0)) {
  stopifnot(ncol(df) == length(headers), length(headers) == length(types), sum(groups) == length(headers))
  addWorksheet(wb, sheet, gridLines = FALSE)
  writeData(wb, sheet, title, startRow = 1)
  addStyle(wb, sheet, st$title, rows = 1, cols = 1)
  writeData(wb, sheet, paste0(seq_along(notes), ". ", notes), startRow = 2)
  addStyle(wb, sheet, st$note, rows = 1 + seq_along(notes), cols = 1)

  group_row <- length(notes) + 3
  header_row <- group_row + 1
  first_data <- header_row + 1
  last_data <- header_row + nrow(df)
  ends <- cumsum(groups)
  starts <- ends - groups + 1
  for (k in seq_along(groups)) {
    writeData(wb, sheet, trimws(names(groups)[k]), startRow = group_row, startCol = starts[k])
    if (groups[k] > 1) mergeCells(wb, sheet, cols = starts[k]:ends[k], rows = group_row)
  }
  addStyle(wb, sheet, st$group, rows = group_row, cols = seq_along(headers), gridExpand = TRUE)
  writeData(wb, sheet, as.data.frame(t(headers)), startRow = header_row, colNames = FALSE)
  addStyle(wb, sheet, st$header, rows = header_row, cols = seq_along(headers), gridExpand = TRUE)
  setRowHeights(wb, sheet, rows = header_row, heights = 42)

  writeData(wb, sheet, as.data.frame(df), startRow = first_data, colNames = FALSE, keepNA = FALSE)
  if (nrow(df) > 0) {
    for (j in seq_along(types)) {
      addStyle(wb, sheet, st[[types[j]]], rows = first_data:last_data, cols = j, gridExpand = TRUE, stack = TRUE)
    }
  }
  w <- unname(widths[types])
  w[seq_along(id_widths)] <- id_widths
  w[headers %in% wide_text] <- 34
  setColWidths(wb, sheet, cols = seq_along(headers), widths = w)
  addFilter(wb, sheet, rows = header_row, cols = seq_along(headers))
  freezePane(wb, sheet, firstActiveRow = first_data, firstActiveCol = freeze_cols + 1)
}

result_cols <- c("Step 1 result", "Step 2 result", "Note")

add_table_sheet(
  "ST11",
  "Supplementary Table 11. Two-step MR of genetic liability to T2D, cardiometabolic traits and PrCa risk, by ancestry.",
  c("91 mediator GWASs of 37 cardiometabolic traits (EUR 37, EAS 23, AFR 21, AMR 10). Step 1 used the T2D instruments of the main analysis; Step 2 instruments were SNPs associated with the mediator at P < 5×10⁻⁸, LD-clumped at r² < 0·001. Units and sources of each mediator GWAS are given in Supplementary Table 1.",
    notes_common[1], fdr_note("within each ancestry"), notes_common[2:4]),
  tab_cardio, c("Ancestry group", "Category", "Trait", step_headers), c("text", "text", "text", step_types),
  c(" " = 3, step_groups), id_widths = c(20, 16, 36), freeze_cols = 3, wide_text = result_cols
)

add_table_sheet(
  "ST12",
  "Supplementary Table 12. Two-step MR of genetic liability to T2D, sex hormone–related traits and PrCa risk.",
  c("Sex hormone–related traits from UK Biobank GWASs in men of European ancestry (Ruth et al., 2020). Step 1 used the T2D instruments of the main analysis; Step 2 instruments were SNPs associated with the mediator at P < 5×10⁻⁸, LD-clumped at r² < 0·001. Units and sources are given in Supplementary Table 1.",
    notes_common[1], fdr_note("across the four traits"), notes_common[2:4]),
  tab_sexhorm, c("Ancestry group", "Trait", step_headers), c("text", "text", step_types),
  c(" " = 2, step_groups), id_widths = c(16, 30), freeze_cols = 2, wide_text = result_cols
)

add_table_sheet(
  "ST13",
  "Supplementary Table 13. Two-step MR of genetic liability to T2D, plasma proteins and PrCa risk (UKB-PPP).",
  c("UKB-PPP Olink pQTL GWAS (combined ancestries, n = 52,363): 2,940 assays (2,922 proteins). Step 1 used the T2D instruments of the main analysis; Step 2 instruments were cis-pQTLs (P < 5×10⁻⁸ within ±1 Mb of the transcription start site of the encoding gene), LD-clumped at r² < 0·001.",
    notes_common[1], fdr_note("across all assays"), notes_common[2:4],
    "Colocalisation (see Supplementary Table 14) was performed for the candidate proteins. Prioritised: candidate mediator with colocalisation support (PP.H4 ≥ 0·8)."),
  tab_proteins,
  c("Olink assay", "Gene", "Protein", "UniProt", step_headers,
    "Colocalisation PP.H4", "Colocalisation method", "Colocalisation supported", "Prioritised (two-step MR + colocalisation)"),
  c("text", "text", "text", "text", step_types, "pp", "text", "text", "text"),
  c(" " = 4, step_groups, "Colocalisation" = 4), id_widths = c(26, 10, 34, 10), freeze_cols = 2,
  wide_text = result_cols
)

add_table_sheet(
  "ST15",
  "Supplementary Table 15. Two-step MR of genetic liability to T2D, plasma metabolites and PrCa risk (CLSA).",
  c("CLSA metabolite GWAS (Chen et al., 2023): 1,091 metabolites; N is the GWAS sample size of each metabolite. Step 1 used the T2D instruments of the main analysis; Step 2 instruments were SNPs associated with the metabolite at P < 5×10⁻⁸ with MAF > 0·01, outside the MHC region, LD-clumped at r² < 0·001 (10 Mb window, 1000 Genomes EUR).",
    notes_common[1], fdr_note("across all metabolites"), notes_common[2:4],
    "An asterisk after a metabolite name marks a compound whose identity has not been confirmed against an authentic standard (Metabolon). Colocalisation: see Supplementary Table 16."),
  tab_metabolites,
  c("Metabolite", "Metabolon ID", "GWAS Catalog accession", "N", step_headers,
    "Colocalisation PP.H4 (highest across IV regions)", "Colocalisation supported"),
  c("text", "text", "text", "int", step_types, "pp", "text"),
  c(" " = 4, step_groups, "Colocalisation" = 2), id_widths = c(34, 12, 14, 7), freeze_cols = 1,
  wide_text = result_cols
)

add_table_sheet(
  "ST14",
  "Supplementary Table 14. Colocalisation of plasma protein levels (UKB-PPP) and PrCa risk for the candidate proteins.",
  c(paste0("Proteins that passed the two-step MR (", nrow(tab_coloc_proteins), "). Protein GWAS: UKB-PPP Olink (combined ancestries, n = 52,363). PrCa GWAS: European ancestry (122,188 cases, 604,640 controls)."),
    "Region: ±500 kb around the lead cis-pQTL (the strongest association within ±1 Mb of the transcription start site). Variants with MAF > 0·01 and outside the MHC region; LD matrix from 1000 Genomes EUR (n = 503).",
    coloc_method_note, coloc_hypotheses),
  tab_coloc_proteins,
  c("Olink assay", "Gene", "Protein", "Chromosome", "Lead cis-pQTL", "Lead cis-pQTL position", "Region start", "Region end",
    "No. of SNPs", coloc_pp_headers, "Credible sets (protein)", "Credible sets (PrCa)", "Top SNP, protein credible set",
    "Top SNP, PrCa credible set", coloc_pp_headers, coloc_tail_headers),
  coloc_types, coloc_groups, id_widths = c(26, 10, 34), freeze_cols = 2, wide_text = "Note"
)

add_table_sheet(
  "ST16",
  "Supplementary Table 16. Colocalisation of plasma metabolite levels (CLSA) and PrCa risk for the candidate metabolites.",
  c(paste0("Metabolites that passed the two-step MR (", n_distinct(tab_coloc_metabolites$metabolite_id), "); one row per Step 2 instrument. PrCa GWAS: European ancestry (122,188 cases, 604,640 controls)."),
    "Region: ±500 kb around each Step 2 instrument. Variants with MAF > 0·01 and outside the MHC region; LD matrix from 1000 Genomes EUR. A metabolite was considered colocalised if any of its regions had PP.H4 ≥ 0·8.",
    coloc_method_note, coloc_hypotheses),
  tab_coloc_metabolites,
  c("Metabolite", "Metabolon ID", "GWAS Catalog accession", "Chromosome", "Step 2 IV", "IV position", "Region start",
    "Region end", "No. of SNPs", coloc_pp_headers, "Credible sets (metabolite)", "Credible sets (PrCa)",
    "Top SNP, metabolite credible set", "Top SNP, PrCa credible set", coloc_pp_headers, coloc_tail_headers),
  coloc_types, c(" " = 3, "Region (GRCh38)" = 6, "coloc.abf" = 5,
                 "coloc.susie (credible-set pair with the highest PP.H4)" = 9, "Result" = 4),
  id_widths = c(20, 12, 14), freeze_cols = 1, wide_text = "Note"
)

saveWorkbook(wb, out_file, overwrite = TRUE)

# --- Console summary ---
count_line <- function(name, d) {
  cat(sprintf("%-22s rows %5d | Step 1 passed %4d | Step 2 tested %4d | Step 2 passed %3d | candidates %d\n",
              name, nrow(d), sum(d$s1_outcome == "Passed"), sum(d$s2_tested), sum(d$s2_outcome == "Passed"),
              sum(d$candidate == "Yes")))
}
count_line("Cardiometabolic", cardio)
count_line("Sex hormone-related", sexhorm)
count_line("Proteins", proteins)
count_line("Metabolites", metabolites)
cat("Colocalisation supported (proteins):", paste(coloc_proteins$gene[coloc_proteins$supported == "Yes"], collapse = ", "), "\n")
cat("Saved:", out_file, "\n")
