library(coloc)
library(ieugwasr)
library(dplyr)
library(stringr)
library(vroom)
library(readr)
library(purrr)
library(tibble)

# =================================
# Variable and directory settings #
# =================================
analysis_dir <- "MediationAnalysis_Metabolome"
two_step_MR_results_dir <- file.path(analysis_dir, "MetaAnalysis/TwoStepMR_Results")
coloc_dir <- file.path(analysis_dir, "Colocalization")
sub_dirs <- c("HarmonisedData", "Results")
cohorts <- c("CLSA", "METSIM")

coloc_dirs <- setNames(file.path(coloc_dir, sub_dirs), sub_dirs)

all_dirs <- lapply(cohorts, function(cohort) {
  lapply(coloc_dirs, file.path, cohort)
})
names(all_dirs) <- cohorts

rapply(all_dirs, dir.create, recursive = TRUE, showWarnings = FALSE)


# Metabolites identified as significant in two-Step MR
mediator_candidates <- vroom(file.path(two_step_MR_results_dir, "TwoStepMR_NegativeMediationEffect_Metabolites.tsv"),
                             col_select = c(CLSA_GCST_num, Metabolites_CLSA, Metabolon_ID, Metabolites_METSIM, Step2MR_meta_cohort)) %>%
  mutate(
    in_CLSA  = grepl("CLSA", Step2MR_meta_cohort),
    in_METSIM  = grepl("METSIM", Step2MR_meta_cohort)
  )  # Cohort inclusion indicators for Step2 MR


# Prostate cancer GWAS data
PrCa_GWAS <- vroom("Sumstats/PrCa/Processed/EUR_PrCaGWAS_processed.txt.gz",
                   col_types = cols(chr = col_character(), pos = col_double(), EA = col_character(), NEA = col_character()),
                   col_select = c(SNP, chr, pos, EA, NEA, EAF, beta, se, MLOG10P))


# LD reference panel & plink
plink_path <- "ReferenceData/plink_linux_x86_64_20241022/plink"
ld_ref_path <- "ReferenceData/1kg.v3_GRCh38/EUR"
ld_ref_required_files <- paste0(ld_ref_path, c(".bed", ".bim", ".fam"))

if (!all(file.exists(ld_ref_required_files))) {
  stop(
    "GRCh38 LD reference files are missing: ",
    paste(ld_ref_required_files[!file.exists(ld_ref_required_files)], collapse = ", "),
    "\nCreate them with: python ReferenceData/Create_1kg_GRCh38_PLINK.py --pop EUR"
  )
}

# LD reference bim file
ld_bim <- vroom(paste0(ld_ref_path, ".bim"),
                col_names = c("chr_ref", "SNP", "CM", "pos_ref", "A1_ref", "A2_ref"),
                col_select = c("SNP", "chr_ref", "pos_ref", "A1_ref", "A2_ref"),
                col_types = cols(
                  chr_ref = col_character(),
                  pos_ref = col_double(),
                  A1_ref = col_character(),
                  A2_ref = col_character())) 




# =========================
# Cohort-specific settings
# =========================
cohort_configurations <- list(
  CLSA = list(
    flag_col = "in_CLSA",
    id_col = "CLSA_GCST_num",
    metabolite_name_col = "Metabolites_CLSA",
    iv_path_template = file.path(analysis_dir, "CLSA/Step2MR/Results/Data/{ID}_Data.txt"),
    metabolite_gwas_path_template = "/mnt/data1/tyamanaka/CLSA_Metabolome_Processed/{ID}.txt.gz",
    sample_size = 8299
  ),
  METSIM = list(
    flag_col = "in_METSIM",
    id_col = "Metabolon_ID",
    metabolite_name_col = "Metabolites_METSIM",
    iv_path_template = file.path(analysis_dir, "METSIM/Step2MR/Results/Data/{ID}_Data.txt"),
    metabolite_gwas_path_template = "/mnt/data1/tyamanaka/METSIM_Metabolome_Processed/{ID}.txt.gz",
    sample_size = 6136
  )
)


# ==========================================
# Helper: read metabolite GWAS by cohort
# ==========================================
read_metabolite_gwas <- function(cohort_name, metabolite_gwas_path) {
  
  if (cohort_name == "CLSA") {
    metabolite_gwas <- vroom(
      metabolite_gwas_path,
      col_types = cols(
        chr = col_character(),
        pos = col_double(),
        EA = col_character(),
        NEA = col_character(),
        EAF = col_double(),
        beta = col_double(),
        se = col_double(),
        MLOG10P = col_double()
      ),
      col_select = c(SNP, chr, pos, EA, NEA, EAF, beta, se, MLOG10P),
      show_col_types = FALSE
    ) %>%
      mutate(MAF = pmin(EAF, 1 - EAF)) %>%
      select(SNP, chr, pos, EA, NEA, MAF, beta, se, MLOG10P)
    
  } else if (cohort_name == "METSIM") {
    metabolite_gwas <- vroom(
      metabolite_gwas_path,
      col_types = cols(
        chr = col_character(),
        pos = col_double(),
        EA = col_character(),
        NEA = col_character(),
        MAF = col_double(),
        beta = col_double(),
        se = col_double(),
        MLOG10P = col_double()
      ),
      col_select = c(SNP, chr, pos, EA, NEA, MAF, beta, se, MLOG10P),
      show_col_types = FALSE
    )
    
  } else {
    stop("Unsupported cohort_name: ", cohort_name)
  }
  
  metabolite_gwas
}

# ==========================================
# Single-IV window colocalization function
# ==========================================
run_colocalization_for_iv_window <- function(
    cohort_name, metabolite_id, iv_snp, iv_chr, iv_pos,
    metabolite_gwas, metabolite_sample_size,
    prca_gwas, ld_bim, ld_ref_path, plink_path, output_dirs
) {
  empty_coloc <- data.frame(
    nsnps = NA, PP.H0.abf = NA, PP.H1.abf = NA,
    PP.H2.abf = NA, PP.H3.abf = NA, PP.H4.abf = NA
  )
  
  empty_coloc_susie <- data.frame(
    metabolite_hit = NA_character_,
    PrCa_hit = NA_character_,
    PP.H0.abf = NA, PP.H1.abf = NA, PP.H2.abf = NA,
    PP.H3.abf = NA, PP.H4.abf = NA,
    susie_used = FALSE,
    ncs_metabolite = NA,
    ncs_PrCa = NA
  )
  
  
  region_start <- iv_pos - 500000
  region_end   <- iv_pos + 500000
  
  metabolite_snps_window <- metabolite_gwas %>%
    filter(chr == iv_chr) %>%
    filter(between(pos, region_start, region_end)) %>%
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%
    filter(!is.na(MAF)) %>%
    filter(MAF > 0.01)
  
  prca_snps_window <- prca_gwas %>%
    filter(chr == iv_chr) %>%
    filter(between(pos, region_start, region_end)) %>%
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%
    mutate(MAF = pmin(EAF, 1 - EAF)) %>%
    filter(!is.na(MAF)) %>%
    filter(MAF > 0.01)
  
  if (nrow(metabolite_snps_window) == 0 || nrow(prca_snps_window) == 0) {
    return(list(coloc = empty_coloc, coloc_susie = empty_coloc_susie))
  }
  
  matched_snps <- inner_join(
    metabolite_snps_window,
    prca_snps_window,
    by = c("SNP", "chr", "pos"),
    suffix = c("_metabolite", "_PrCa")
  )
  
  matched_snps_filtered <- matched_snps %>%
    rowwise() %>%
    mutate(
      allele_pair_metabolite = paste(sort(c(EA_metabolite, NEA_metabolite)), collapse = "_"),
      allele_pair_PrCa = paste(sort(c(EA_PrCa, NEA_PrCa)), collapse = "_")
    ) %>%
    ungroup() %>%
    filter(allele_pair_metabolite == allele_pair_PrCa)
  
  if (nrow(matched_snps_filtered) == 0) {
    return(list(coloc = empty_coloc, coloc_susie = empty_coloc_susie))
  }
  
  LD_matrix <- ieugwasr::ld_matrix(
    matched_snps_filtered$SNP,
    with_alleles = FALSE,
    bfile = ld_ref_path,
    plink_bin = plink_path
  )
  
  analyzed_snps <- rownames(LD_matrix)
  
  analyzed_snps_combined <- inner_join(
    ld_bim %>% filter(SNP %in% analyzed_snps),
    matched_snps_filtered,
    by = "SNP"
  ) %>%
    mutate(
      coord_mismatch = as.character(chr) != as.character(chr_ref) |
        as.numeric(pos) != as.numeric(pos_ref)
    )
  
  if (any(analyzed_snps_combined$coord_mismatch, na.rm = TRUE)) {
    message(
      "Dropping ",
      sum(analyzed_snps_combined$coord_mismatch, na.rm = TRUE),
      " SNP(s) with GWAS/LD reference coordinate mismatch for ",
      metabolite_id, " / ", iv_snp, " in ", cohort_name
    )
    analyzed_snps_combined <- analyzed_snps_combined %>%
      filter(!coord_mismatch)
  }
  
  if (nrow(analyzed_snps_combined) == 0) {
    return(list(coloc = empty_coloc, coloc_susie = empty_coloc_susie))
  }

  analyzed_snps_combined <- analyzed_snps_combined %>%
    select(-coord_mismatch)
  
  harmonized_data <- analyzed_snps_combined %>%
    rowwise() %>%
    mutate(
      allele_pair_ref = paste(sort(c(A1_ref, A2_ref)), collapse = "_")
    ) %>%
    ungroup() %>%
    filter(allele_pair_ref == allele_pair_metabolite) %>%
    mutate(
      beta_metabolite_harmonized = if_else(EA_metabolite == A1_ref, beta_metabolite, -beta_metabolite),
      beta_PrCa_harmonized = if_else(EA_PrCa == A1_ref, beta_PrCa, -beta_PrCa)
    ) %>%
    select(
      SNP, chr = chr_ref, pos = pos_ref, EA = A1_ref, NEA = A2_ref,
      MAF_metabolite, beta_metabolite = beta_metabolite_harmonized, se_metabolite, MLOG10P_metabolite,
      MAF_PrCa, beta_PrCa = beta_PrCa_harmonized, se_PrCa, MLOG10P_PrCa
    )
  
  if (nrow(harmonized_data) == 0) {
    return(list(coloc = empty_coloc, coloc_susie = empty_coloc_susie))
  }
  
  LD_matrix <- LD_matrix[harmonized_data$SNP, harmonized_data$SNP]
  
  window_label <- paste0(iv_snp, "_chr", iv_chr, "_", iv_pos)
  coloc_result_file <- file.path(output_dirs$Results, paste0(metabolite_id, "_", window_label, "_coloc.txt"))
  coloc_susie_result_file <- file.path(output_dirs$Results, paste0(metabolite_id, "_", window_label, "_coloc_SuSiE.txt"))
  unlink(c(coloc_result_file, coloc_susie_result_file), force = TRUE)
  
  write_tsv(
    harmonized_data,
    file = file.path(output_dirs$HarmonisedData, paste0(metabolite_id, "_", window_label, "_HarmonisedData.txt"))
  )
  
  metabolite_dataset <- list(
    beta = harmonized_data$beta_metabolite,
    varbeta = harmonized_data$se_metabolite^2,
    N = metabolite_sample_size,
    type = "quant",
    snp = harmonized_data$SNP,
    position = harmonized_data$pos,
    MAF = harmonized_data$MAF_metabolite,
    LD = LD_matrix
  )
  
  prca_dataset <- list(
    beta = harmonized_data$beta_PrCa,
    varbeta = harmonized_data$se_PrCa^2,
    N = 726828,
    type = "cc",
    s = 122188 / 726828,
    snp = harmonized_data$SNP,
    position = harmonized_data$pos,
    MAF = harmonized_data$MAF_PrCa,
    LD = LD_matrix
  )
  
  # Standard coloc
  coloc_result <- coloc.abf(metabolite_dataset, prca_dataset)
  coloc_res_row <- as.data.frame(t(unname(coloc_result$summary)))
  names(coloc_res_row) <- names(coloc_result$summary)
  
  write_tsv(
    coloc_res_row,
    file = coloc_result_file
  )
  
  # SuSiE: if failed / no usable result, fall back to coloc
  coloc_susie_res_row <- tryCatch(
    {
      set.seed(2)
      SuSiE_metabolite <- runsusie(
        metabolite_dataset,
        maxit = 100,
        repeat_until_convergence = FALSE
      )
      SuSiE_PrCa <- runsusie(
        prca_dataset,
        maxit = 100,
        repeat_until_convergence = FALSE
      )
      
      ncs_metabolite <- if (is.null(SuSiE_metabolite$sets$cs)) 0 else length(SuSiE_metabolite$sets$cs)
      ncs_PrCa <- if (is.null(SuSiE_PrCa$sets$cs)) 0 else length(SuSiE_PrCa$sets$cs)
      
      message("Metabolite: ", metabolite_id, " / IV: ", iv_snp,
              " / Number of credible sets in metabolite: ", ncs_metabolite)
      message("Metabolite: ", metabolite_id, " / IV: ", iv_snp,
              " / Number of credible sets in PrCa: ", ncs_PrCa)
      
      coloc_susie_result <- coloc.susie(SuSiE_metabolite, SuSiE_PrCa)
      
      coloc_susie_summary <- tryCatch(
        as.data.frame(coloc_susie_result$summary),
        error = function(e) NULL
      )
      
      if (is.null(coloc_susie_summary) || nrow(coloc_susie_summary) == 0) {
        data.frame(
          metabolite_hit = NA_character_,
          PrCa_hit = NA_character_,
          PP.H0.abf = NA, PP.H1.abf = NA, PP.H2.abf = NA,
          PP.H3.abf = NA, PP.H4.abf = NA,
          susie_used = FALSE,
          ncs_metabolite = ncs_metabolite,
          ncs_PrCa = ncs_PrCa
        )
      } else {
        write_tsv(
          coloc_susie_summary,
          file = coloc_susie_result_file
        )
        
        max_pp_h4_row <- coloc_susie_summary %>%
          slice_max(order_by = PP.H4.abf, n = 1, with_ties = FALSE)
        
        data.frame(
          metabolite_hit = max_pp_h4_row$hit1,
          PrCa_hit = max_pp_h4_row$hit2,
          PP.H0.abf = max_pp_h4_row$PP.H0.abf,
          PP.H1.abf = max_pp_h4_row$PP.H1.abf,
          PP.H2.abf = max_pp_h4_row$PP.H2.abf,
          PP.H3.abf = max_pp_h4_row$PP.H3.abf,
          PP.H4.abf = max_pp_h4_row$PP.H4.abf,
          susie_used = TRUE,
          ncs_metabolite = ncs_metabolite,
          ncs_PrCa = ncs_PrCa
        )
      }
    },
    error = function(e) {
      message("SuSiE failed for ", metabolite_id, " / ", iv_snp, " in ", cohort_name, ": ", e$message)
      data.frame(
        metabolite_hit = NA_character_,
        PrCa_hit = NA_character_,
        PP.H0.abf = NA, PP.H1.abf = NA, PP.H2.abf = NA,
        PP.H3.abf = NA, PP.H4.abf = NA,
        susie_used = FALSE,
        ncs_metabolite = NA,
        ncs_PrCa = NA
      )
    }
  )
  
  return(list(coloc = coloc_res_row, coloc_susie = coloc_susie_res_row))
}

# ==========================================
# Per-metabolite analysis across all IV SNPs
# ==========================================
run_metabolite_analysis_for_cohort <- function(
    cohort_name, metabolite_id, metabolite_name, metabolite_gwas_path, iv_file_path,
    metabolite_sample_size, prca_gwas, ld_bim, ld_ref_path, plink_path, output_dirs
) {
  
  empty_summary <- data.frame(
    n_windows = NA,
    n_coloc_h4_ge_0_8 = NA,
    n_susie_h4_ge_0_8 = NA,
    any_coloc_h4_ge_0_8 = NA,
    any_susie_h4_ge_0_8 = NA,
    colocalized_by_rule = NA
  )
  
  if (!file.exists(metabolite_gwas_path)) {
    message("Metabolite GWAS file not found: ", metabolite_gwas_path)
    return(list(summary = empty_summary, per_iv = NULL))
  }
  
  if (!file.exists(iv_file_path)) {
    message("IV file not found: ", iv_file_path)
    return(list(summary = empty_summary, per_iv = NULL))
  }
  
  metabolite_gwas <- read_metabolite_gwas(
    cohort_name = cohort_name,
    metabolite_gwas_path = metabolite_gwas_path
  )
  
  iv_data <- vroom(
    iv_file_path,
    col_types = cols(),
    col_select = c(SNP),
    show_col_types = FALSE
  ) %>%
    distinct(SNP)
  
  iv_positions <- inner_join(
    iv_data,
    metabolite_gwas %>% select(SNP, chr, pos),
    by = "SNP"
  ) %>%
    distinct(SNP, chr, pos)
  
  if (nrow(iv_positions) == 0) {
    message("No IV positions found in metabolite GWAS for ", metabolite_id, " in ", cohort_name)
    return(list(summary = empty_summary, per_iv = NULL))
  }
  
  per_iv_results <- vector("list", nrow(iv_positions))
  
  for (j in seq_len(nrow(iv_positions))) {
    iv_row <- iv_positions[j, ]
    
    iv_result <- run_colocalization_for_iv_window(
      cohort_name = cohort_name,
      metabolite_id = metabolite_id,
      iv_snp = iv_row$SNP,
      iv_chr = iv_row$chr,
      iv_pos = iv_row$pos,
      metabolite_gwas = metabolite_gwas,
      metabolite_sample_size = metabolite_sample_size,
      prca_gwas = prca_gwas,
      ld_bim = ld_bim,
      ld_ref_path = ld_ref_path,
      plink_path = plink_path,
      output_dirs = output_dirs
    )
    
    coloc_row <- iv_result$coloc
    susie_row <- iv_result$coloc_susie
    
    per_iv_results[[j]] <- data.frame(
      metabolite_id = metabolite_id,
      metabolite_name = metabolite_name,
      cohort = cohort_name,
      iv_snp = iv_row$SNP,
      iv_chr = iv_row$chr,
      iv_pos = iv_row$pos,
      
      # coloc-only summary table columns
      Metabolite = metabolite_name,
      SNP = iv_row$SNP,
      chr = iv_row$chr,
      PP_H0 = coloc_row$PP.H0.abf,
      PP_H1 = coloc_row$PP.H1.abf,
      PP_H2 = coloc_row$PP.H2.abf,
      PP_H3 = coloc_row$PP.H3.abf,
      PP_H4 = coloc_row$PP.H4.abf,
      nSNP = coloc_row$nsnps,
      
      # detailed columns
      coloc_nsnps = coloc_row$nsnps,
      coloc_PP.H0.abf = coloc_row$PP.H0.abf,
      coloc_PP.H1.abf = coloc_row$PP.H1.abf,
      coloc_PP.H2.abf = coloc_row$PP.H2.abf,
      coloc_PP.H3.abf = coloc_row$PP.H3.abf,
      coloc_PP.H4.abf = coloc_row$PP.H4.abf,
      susie_metabolite_hit = susie_row$metabolite_hit,
      susie_PrCa_hit = susie_row$PrCa_hit,
      susie_PP.H0.abf = susie_row$PP.H0.abf,
      susie_PP.H1.abf = susie_row$PP.H1.abf,
      susie_PP.H2.abf = susie_row$PP.H2.abf,
      susie_PP.H3.abf = susie_row$PP.H3.abf,
      susie_PP.H4.abf = susie_row$PP.H4.abf,
      susie_used = susie_row$susie_used,
      ncs_metabolite = susie_row$ncs_metabolite,
      ncs_PrCa = susie_row$ncs_PrCa
    )
  }
  
  per_iv_df <- bind_rows(per_iv_results)
  
  per_iv_df <- per_iv_df %>%
    mutate(
      final_PP.H4 = if_else(susie_used & !is.na(susie_PP.H4.abf), susie_PP.H4.abf, coloc_PP.H4.abf),
      final_method = if_else(susie_used & !is.na(susie_PP.H4.abf), "coloc_susie", "coloc"),
      colocalized_window = !is.na(final_PP.H4) & final_PP.H4 >= 0.8
    )
  
  summary_row <- data.frame(
    n_windows = nrow(per_iv_df),
    n_coloc_h4_ge_0_8 = sum(!is.na(per_iv_df$coloc_PP.H4.abf) & per_iv_df$coloc_PP.H4.abf >= 0.8),
    n_susie_h4_ge_0_8 = sum(!is.na(per_iv_df$susie_PP.H4.abf) & per_iv_df$susie_PP.H4.abf >= 0.8),
    any_coloc_h4_ge_0_8 = any(!is.na(per_iv_df$coloc_PP.H4.abf) & per_iv_df$coloc_PP.H4.abf >= 0.8),
    any_susie_h4_ge_0_8 = any(!is.na(per_iv_df$susie_PP.H4.abf) & per_iv_df$susie_PP.H4.abf >= 0.8),
    colocalized_by_rule = any(per_iv_df$colocalized_window, na.rm = TRUE)
  )
  
  write_tsv(
    per_iv_df,
    file.path(output_dirs$Results, paste0(metabolite_id, "_perIV_colocalization_results.txt"))
  )
  
  return(list(summary = summary_row, per_iv = per_iv_df))
}

# =========================
# Main analysis loop
# =========================
final_results_list <- list()
all_coloc_only_results <- list()
all_selected_method_results <- list()
coloc_only_index <- 1
selected_method_index <- 1

for (i in seq_len(nrow(mediator_candidates))) {
  
  metabolite_data_row <- mediator_candidates[i, ]
  
  results_for_this_metabolite <- list()
  results_for_this_metabolite$metabolite_data <- metabolite_data_row %>%
    select(CLSA_GCST_num, Metabolites_CLSA, Metabolon_ID, Metabolites_METSIM, Step2MR_meta_cohort)
  
  for (cohort_name in names(cohort_configurations)) {
    
    config <- cohort_configurations[[cohort_name]]
    
    if (isTRUE(metabolite_data_row[[config$flag_col]])) {
      
      current_id <- metabolite_data_row[[config$id_col]]
      current_name <- metabolite_data_row[[config$metabolite_name_col]]
      
      metabolite_gwas_path <- str_replace(config$metabolite_gwas_path_template, "\\{ID\\}", current_id)
      iv_file_path <- str_replace(config$iv_path_template, "\\{ID\\}", current_id)
      
      result <- run_metabolite_analysis_for_cohort(
        cohort_name = cohort_name,
        metabolite_id = current_id,
        metabolite_name = current_name,
        metabolite_gwas_path = metabolite_gwas_path,
        iv_file_path = iv_file_path,
        metabolite_sample_size = config$sample_size,
        prca_gwas = PrCa_GWAS,
        ld_bim = ld_bim,
        ld_ref_path = ld_ref_path,
        plink_path = plink_path,
        output_dirs = all_dirs[[cohort_name]]
      )
      
      summary_result <- result$summary
      
      if (!is.null(result$per_iv) && nrow(result$per_iv) > 0) {
        all_coloc_only_results[[coloc_only_index]] <- result$per_iv %>%
          select(Metabolite, cohort, SNP, chr, PP_H0, PP_H1, PP_H2, PP_H3, PP_H4, nSNP)
        coloc_only_index <- coloc_only_index + 1
        
        all_selected_method_results[[selected_method_index]] <- result$per_iv %>%
          mutate(
            use_susie = susie_used & !is.na(susie_PP.H4.abf),
            PP.H0 = if_else(use_susie, susie_PP.H0.abf, coloc_PP.H0.abf),
            PP.H1 = if_else(use_susie, susie_PP.H1.abf, coloc_PP.H1.abf),
            PP.H2 = if_else(use_susie, susie_PP.H2.abf, coloc_PP.H2.abf),
            PP.H3 = if_else(use_susie, susie_PP.H3.abf, coloc_PP.H3.abf),
            PP.H4 = if_else(use_susie, susie_PP.H4.abf, coloc_PP.H4.abf)
          ) %>%
          transmute(
            Metabolon_ID = as.character(metabolite_data_row$Metabolon_ID),
            Metabolites_CLSA = as.character(metabolite_data_row$Metabolites_CLSA),
            Metabolites_METSIM = as.character(metabolite_data_row$Metabolites_METSIM),
            Cohort = cohort,
            `IV-SNP` = iv_snp,
            Chromosome = iv_chr,
            Position = iv_pos,
            PP.H0,
            PP.H1,
            PP.H2,
            PP.H3,
            PP.H4
          )
        selected_method_index <- selected_method_index + 1
      }
      
    } else {
      summary_result <- data.frame(
        n_windows = NA,
        n_coloc_h4_ge_0_8 = NA,
        n_susie_h4_ge_0_8 = NA,
        any_coloc_h4_ge_0_8 = NA,
        any_susie_h4_ge_0_8 = NA,
        colocalized_by_rule = NA
      )
    }
    
    names(summary_result) <- paste0(cohort_name, "_", names(summary_result))
    results_for_this_metabolite[[paste0(cohort_name, "_summary")]] <- summary_result
  }
  
  final_results_list[[i]] <- bind_cols(results_for_this_metabolite)
}

final_summary_df <- bind_rows(final_results_list)

write_tsv(
  final_summary_df,
  file.path(coloc_dirs["Results"], "ColocalizationAnalysis_Summary_All_Metabolites.txt")
)

all_coloc_only_df <- bind_rows(all_coloc_only_results)

write_tsv(
  all_coloc_only_df,
  file.path(coloc_dirs["Results"], "ColocalizationAnalysis_All_IV_Windows_coloc_only.txt")
)

selected_method_df <- bind_rows(all_selected_method_results)

write_tsv(
  selected_method_df,
  file.path(coloc_dirs["Results"], "ColocalizationAnalysis_SelectedMethod_All_IV_Windows.txt")
)
