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
# Colocalization (metabolite GWAS vs prostate cancer GWAS, +/- 500 kb around each Step 2 IV) for the metabolites with a
# negative mediation effect in the CLSA two-step MR (N = 8,299).
analysis_dir <- Sys.getenv("MR_BASE", "11_TwoStepMR_Metabolites")
clsa_gwas_dir <- Sys.getenv("CLSA_GWAS_DIR", "Sumstats/Metabolome/CLSA/Processed")
two_step_MR_results_dir <- file.path(analysis_dir, "TwoStepMR_Results")
coloc_dir <- file.path(analysis_dir, "Colocalization")
coloc_dirs <- list(HarmonisedData = file.path(coloc_dir, "HarmonisedData"),
                   Results = file.path(coloc_dir, "Results"))
invisible(lapply(coloc_dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
metabolite_sample_size <- 8299   # CLSA


# Metabolites identified as significant in two-Step MR
mediator_candidates <- vroom(file.path(two_step_MR_results_dir, "TwoStepMR_NegativeMediationEffect_Metabolites.tsv"),
                             col_select = c(CLSA_GCST, Metabolon_ID, Metabolite),
                             col_types = cols(.default = col_character()))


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
    "\nCreate them with: python common/Create_1kg_GRCh38_PLINK.py --pop EUR"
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


# ==========================================
# Helper: read a metabolite GWAS
# ==========================================
read_metabolite_gwas <- function(metabolite_gwas_path) {
  vroom(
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
}

# ==========================================
# Single-IV window colocalization function
# ==========================================
run_colocalization_for_iv_window <- function(
    metabolite_id, iv_snp, iv_chr, iv_pos,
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
      metabolite_id, " / ", iv_snp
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
      message("SuSiE failed for ", metabolite_id, " / ", iv_snp, ": ", e$message)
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
run_metabolite_analysis <- function(
    metabolite_id, metabolite_name, metabolite_gwas_path, iv_file_path,
    metabolite_sample_size, prca_gwas, ld_bim, ld_ref_path, plink_path, output_dirs
) {

  if (!file.exists(metabolite_gwas_path)) {
    message("Metabolite GWAS file not found: ", metabolite_gwas_path)
    return(invisible(NULL))
  }

  if (!file.exists(iv_file_path)) {
    message("IV file not found: ", iv_file_path)
    return(invisible(NULL))
  }

  metabolite_gwas <- read_metabolite_gwas(metabolite_gwas_path)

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
    message("No IV positions found in metabolite GWAS for ", metabolite_id)
    return(invisible(NULL))
  }

  per_iv_results <- vector("list", nrow(iv_positions))

  for (j in seq_len(nrow(iv_positions))) {
    iv_row <- iv_positions[j, ]

    iv_result <- run_colocalization_for_iv_window(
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
      iv_snp = iv_row$SNP,
      iv_chr = iv_row$chr,
      iv_pos = iv_row$pos,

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

  write_tsv(
    per_iv_df,
    file.path(output_dirs$Results, paste0(metabolite_id, "_perIV_colocalization_results.txt"))
  )

  invisible(per_iv_df)
}

# =========================
# Main analysis loop
# =========================
for (i in seq_len(nrow(mediator_candidates))) {
  metabolite_id <- mediator_candidates$CLSA_GCST[i]
  run_metabolite_analysis(
    metabolite_id = metabolite_id,
    metabolite_name = mediator_candidates$Metabolite[i],
    metabolite_gwas_path = file.path(clsa_gwas_dir, paste0(metabolite_id, ".txt.gz")),
    iv_file_path = file.path(analysis_dir, "Step2MR/Results/Data", paste0(metabolite_id, "_Data.txt")),
    metabolite_sample_size = metabolite_sample_size,
    prca_gwas = PrCa_GWAS,
    ld_bim = ld_bim,
    ld_ref_path = ld_ref_path,
    plink_path = plink_path,
    output_dirs = coloc_dirs
  )
}
message("colocalization: ", nrow(mediator_candidates), " candidate metabolites")
