library(coloc)
library(ieugwasr)
library(dplyr)
library(stringr)
library(vroom)
library(readr)

# =====================================================================================================================
# Colocalisation (coloc.abf / coloc.susie) of the protein (UKB-PPP) and PrCa (EUR) associations for the two-step MR
# candidates: +/-500 kb around the lead cis-pQTL, MAF > 1%, MHC excluded, 1000 Genomes EUR LD.
# =====================================================================================================================
analysis_dir <- Sys.getenv("MR_BASE", "10_TwoStepMR_Proteins")
protein_gwas_dir <- Sys.getenv("PROTEIN_GWAS_DIR", "Sumstats/Proteome/UKBPPP_combined/Processed")
pqtl_sample_size <- as.numeric(Sys.getenv("GWAS_FIXED_N", "54219"))
cis_regions_file <- Sys.getenv("CIS_REGIONS", "10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_CisRegions.tsv")
two_step_MR_results_dir <- file.path(analysis_dir, "TwoStepMR_Results")
coloc_dirs <- list(HarmonisedData = file.path(analysis_dir, "Colocalization/HarmonisedData"),
                   Results = file.path(analysis_dir, "Colocalization/Results"))
invisible(lapply(coloc_dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
key_cols <- c("ProteinID", "gene", "olink_protein")

mediator_candidates <- vroom(file.path(two_step_MR_results_dir, "TwoStepMR_NegativeMediationEffect_Proteins.tsv"),
                             col_types = cols(.default = col_character()), show_col_types = FALSE) %>%
  select(all_of(key_cols))

cis_regions <- vroom(cis_regions_file, col_types = cols(ProteinID = col_character(), Chromosome = col_character()), show_col_types = FALSE)

PrCa_GWAS <- vroom("Sumstats/PrCa/Processed/EUR_PrCaGWAS_processed.txt.gz",
                   col_types = cols(chr = col_character(), pos = col_double(), EA = col_character(), NEA = col_character()),
                   col_select = c(SNP, chr, pos, EA, NEA, EAF, beta, se, MLOG10P))

# LD reference panel & plink
plink_path <- "ReferenceData/plink_linux_x86_64_20241022/plink"
LD_ref_path <- "ReferenceData/1kg.v3_GRCh38/EUR"
LD_ref_required_files <- paste0(LD_ref_path, c(".bed", ".bim", ".fam"))

if (!all(file.exists(LD_ref_required_files))) {
  stop(
    "GRCh38 LD reference files are missing: ",
    paste(LD_ref_required_files[!file.exists(LD_ref_required_files)], collapse = ", "),
    "\nCreate them with: python common/Create_1kg_GRCh38_PLINK.py --pop EUR"
  )
}

# LD reference bim file
LD_bim <- vroom(paste0(LD_ref_path, ".bim"),
                col_names = c("chr_ref", "SNP", "CM", "pos_ref", "A1_ref", "A2_ref"),
                col_select = c("chr_ref", "SNP", "pos_ref", "A1_ref", "A2_ref"),
                col_types = cols(
                  chr_ref = col_character(),
                  pos_ref = col_double(),
                  A1_ref = col_character(),
                  A2_ref = col_character()))


# ==================================
# Colocalization Analysis Function #
# ==================================
# Colocalisation workflow for one protein
run_colocalization <- function(protein_id, pqtl_gwas_path, pqtl_sample_size,
                               cis_regions, prca_gwas, ld_bim, ld_ref_path, plink_path, output_dirs) {

  # Load pQTL GWAS data
  protein_GWAS <- vroom(pqtl_gwas_path,
                         col_types = cols(chr = col_character(), pos = col_double(), EA = col_character(), NEA = col_character()),
                         col_select = c(SNP, chr, pos, EA, NEA, EAF, beta, se, MLOG10P))

  cis_region <- cis_regions %>% filter(ProteinID == protein_id)

  # If no valid cis-region, return empty results
  if(nrow(cis_region) == 0) {
      coloc_res <- data.frame(nsnps=NA, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      coloc_susie_res <- data.frame(pQTL_hit=NA_character_, PrCa_hit=NA_character_, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      return(list(coloc = coloc_res, coloc_susie = coloc_susie_res))
  }

  # --- Data Preparation and Harmonization ---
  protein_snps_cis_region <- protein_GWAS %>%
    filter(chr == cis_region$Chromosome & pos >= cis_region$Cis_Start & pos <= cis_region$Cis_End) %>%
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%
    mutate(MAF = pmin(EAF, 1 - EAF)) %>%
    filter(MAF > 0.01)

  if(nrow(protein_snps_cis_region) == 0 || all(is.na(protein_snps_cis_region$MLOG10P))) {
      coloc_res <- data.frame(nsnps=NA, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      coloc_susie_res <- data.frame(pQTL_hit=NA_character_, PrCa_hit=NA_character_, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      return(list(coloc = coloc_res, coloc_susie = coloc_susie_res))
  }

  protein_lead_pqtl_pos <- protein_snps_cis_region %>%
    filter(MLOG10P == max(MLOG10P, na.rm = TRUE)) %>%
    pull(pos) %>%
    .[1]

  protein_snps_around_lead_pqtl <- protein_GWAS %>%
    filter(chr == cis_region$Chromosome) %>%
    filter(between(pos, protein_lead_pqtl_pos - 500000, protein_lead_pqtl_pos + 500000)) %>%  # Only SNPs within 500 kb of the lead pQTL were used for subsequent analysis.
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%  # Remove MHC region
    mutate(MAF = pmin(EAF, 1 - EAF)) %>%
    filter(MAF > 0.01)

  prca_snps_around_lead_pqtl <- prca_gwas %>%
    filter(chr == cis_region$Chromosome) %>%
    filter(between(pos, protein_lead_pqtl_pos - 500000, protein_lead_pqtl_pos + 500000)) %>%  # Only SNPs within 500 kb of the lead pQTL were used for subsequent analysis.
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%  # Remove MHC region
    mutate(MAF = pmin(EAF, 1 - EAF)) %>%
    filter(MAF > 0.01)

  matched_snps <- inner_join(protein_snps_around_lead_pqtl, prca_snps_around_lead_pqtl, by = c("SNP", "chr", "pos"), suffix = c("_pqtl", "_PrCa"))
  matched_snps_filtered <- matched_snps %>%
    rowwise() %>%
    mutate(allele_pair_pqtl = paste(sort(c(EA_pqtl, NEA_pqtl)), collapse = "_"), allele_pair_PrCa = paste(sort(c(EA_PrCa, NEA_PrCa)), collapse = "_")) %>%
    ungroup() %>%
    filter(allele_pair_pqtl == allele_pair_PrCa)

  if(nrow(matched_snps_filtered) == 0) {
      coloc_res <- data.frame(nsnps=NA, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      coloc_susie_res <- data.frame(pQTL_hit=NA_character_, PrCa_hit=NA_character_, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      return(list(coloc = coloc_res, coloc_susie = coloc_susie_res))
  }

  LD_matrix <- ieugwasr::ld_matrix(matched_snps_filtered$SNP, with_alleles = FALSE, bfile = ld_ref_path, plink_bin = plink_path)
  analyzed_snps <- rownames(LD_matrix)
  analyzed_snps_combined <- inner_join(ld_bim %>% filter(SNP %in% analyzed_snps), matched_snps_filtered, by = "SNP") %>%
    mutate(chr = as.character(chr), chr_ref = as.character(chr_ref), pos = as.double(pos), pos_ref = as.double(pos_ref))

  coordinate_mismatches <- analyzed_snps_combined %>%
    filter(chr != chr_ref | pos != pos_ref)

  if(nrow(coordinate_mismatches) > 0) {
    message(
      "Dropping ", nrow(coordinate_mismatches), " SNPs with GWAS/LD-reference coordinate mismatches for ",
      protein_id, "."
    )
  }

  analyzed_snps_combined <- analyzed_snps_combined %>%
    filter(chr == chr_ref & pos == pos_ref)

  if(nrow(analyzed_snps_combined) == 0) {
      coloc_res <- data.frame(nsnps=NA, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      coloc_susie_res <- data.frame(pQTL_hit=NA_character_, PrCa_hit=NA_character_, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      return(list(coloc = coloc_res, coloc_susie = coloc_susie_res))
  }

  harmonized_data <- analyzed_snps_combined %>%
    rowwise() %>%
    mutate(allele_pair_ref = paste(sort(c(A1_ref, A2_ref)), collapse = "_")) %>%
    ungroup() %>%
    filter(allele_pair_ref == allele_pair_pqtl) %>%
    mutate(beta_pqtl_harmonized = if_else(EA_pqtl == A1_ref, beta_pqtl, -beta_pqtl), beta_PrCa_harmonized = if_else(EA_PrCa == A1_ref, beta_PrCa, -beta_PrCa)) %>%
    select(SNP, chr = chr_ref, pos = pos_ref, EA = A1_ref, NEA = A2_ref, MAF_pqtl, beta_pqtl = beta_pqtl_harmonized, se_pqtl, MLOG10P_pqtl, MAF_PrCa, beta_PrCa = beta_PrCa_harmonized, se_PrCa, MLOG10P_PrCa)

  if(nrow(harmonized_data) == 0) {
      coloc_res <- data.frame(nsnps=NA, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      coloc_susie_res <- data.frame(pQTL_hit=NA_character_, PrCa_hit=NA_character_, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
      return(list(coloc = coloc_res, coloc_susie = coloc_susie_res))
  }

  LD_matrix <- LD_matrix[harmonized_data$SNP, harmonized_data$SNP, drop = FALSE]

  write_tsv(harmonized_data, file = file.path(output_dirs$HarmonisedData, paste0(protein_id, "_HarmonisedData.txt")))


  # --- Dataset Preparation & Colocalization ---

  pqtl_dataset <- list(beta = harmonized_data$beta_pqtl, varbeta = harmonized_data$se_pqtl^2, N = pqtl_sample_size, type = "quant", snp = harmonized_data$SNP, position = harmonized_data$pos, MAF = harmonized_data$MAF_pqtl, LD = LD_matrix)
  prca_dataset <- list(beta = harmonized_data$beta_PrCa, varbeta = harmonized_data$se_PrCa^2, N = 726828, type = "cc", s = 122188 / 726828, snp = harmonized_data$SNP, position = harmonized_data$pos, MAF = harmonized_data$MAF_PrCa, LD = LD_matrix)

  coloc_result <- coloc.abf(pqtl_dataset, prca_dataset)
  coloc_res_row <- as.data.frame(t(unname(coloc_result$summary)))
  names(coloc_res_row) <- names(coloc_result$summary)

  # SuSiE-based colocalisation
  coloc_susie_res_row <- tryCatch(
    {
      # Run SuSiE on each trait
      SuSiE_pqtl <- runsusie(pqtl_dataset, maxit = 100, repeat_until_convergence = FALSE)
      SuSiE_PrCa <- runsusie(prca_dataset, maxit = 100, repeat_until_convergence = FALSE)

      # --- Check credible sets ---
      ncs_pqtl <- if (is.null(SuSiE_pqtl$sets$cs)) 0 else length(SuSiE_pqtl$sets$cs)
      ncs_PrCa <- if (is.null(SuSiE_PrCa$sets$cs)) 0 else length(SuSiE_PrCa$sets$cs)
      message("Number of credible sets in pQTL: ", ncs_pqtl)
      message("Number of credible sets in PrCa: ", ncs_PrCa)

      # Colocalisation with SuSiE credible sets
      coloc_susie_result <- coloc.susie(SuSiE_pqtl, SuSiE_PrCa)

      write_tsv(
        coloc_susie_result$summary,
        file = file.path(output_dirs$Results, paste0(protein_id, "_coloc_SuSiE.txt"))
      )

      # Extract the row with the largest posterior probability for H4
      max_pp_h4_row <- coloc_susie_result$summary %>%
        slice_max(order_by = PP.H4.abf, n = 1)

      # Return a single-row data.frame (success case)
      data.frame(
        pQTL_hit  = max_pp_h4_row$hit1,
        PrCa_hit  = max_pp_h4_row$hit2,
        PP.H0.abf = max_pp_h4_row$PP.H0.abf,
        PP.H1.abf = max_pp_h4_row$PP.H1.abf,
        PP.H2.abf = max_pp_h4_row$PP.H2.abf,
        PP.H3.abf = max_pp_h4_row$PP.H3.abf,
        PP.H4.abf = max_pp_h4_row$PP.H4.abf
      )
    },
    error = function(e) {
      # In case of any error, propagate a row of NAs
      message("SuSiE failed for ", protein_id, ": ", e$message)
      data.frame(
        pQTL_hit  = NA_character_, PrCa_hit  = NA_character_,
        PP.H0.abf = NA, PP.H1.abf = NA, PP.H2.abf = NA,
        PP.H3.abf = NA, PP.H4.abf = NA
      )
    }
  )


  return(list(coloc = coloc_res_row, coloc_susie = coloc_susie_res_row))
}


# =========================
# Colocalization analysis #
# =========================
na_coloc <- data.frame(nsnps=NA, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)
na_susie <- data.frame(pQTL_hit=NA_character_, PrCa_hit=NA_character_, PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA, PP.H3.abf=NA, PP.H4.abf=NA)

final_results_list <- list()
for (i in seq_len(nrow(mediator_candidates))) {
  protein_data_row <- mediator_candidates[i, ]
  gwas_path <- file.path(protein_gwas_dir, paste0(protein_data_row$ProteinID, ".txt.gz"))
  if (file.exists(gwas_path)) {
    result <- run_colocalization(
      protein_id = protein_data_row$ProteinID, pqtl_gwas_path = gwas_path, pqtl_sample_size = pqtl_sample_size,
      cis_regions = cis_regions, prca_gwas = PrCa_GWAS, ld_bim = LD_bim, ld_ref_path = LD_ref_path,
      plink_path = plink_path, output_dirs = coloc_dirs)
  } else {
    result <- list(coloc = na_coloc, coloc_susie = na_susie)
  }
  names(result$coloc) <- paste0("coloc_", names(result$coloc))
  names(result$coloc_susie) <- paste0("coloc_SuSiE_", names(result$coloc_susie))
  final_results_list[[i]] <- bind_cols(protein_data_row, result$coloc, result$coloc_susie)
}
final_summary_df <- bind_rows(final_results_list)
write_tsv(final_summary_df, file.path(coloc_dirs$Results, "ColocalizationAnalysis_Summary_All_Proteins.txt"), na = "NA")

# PP used for the selection: coloc.susie when it gave a result, otherwise coloc.abf
if (nrow(final_summary_df) > 0) {
  susie_available <- !is.na(final_summary_df$coloc_SuSiE_PP.H4.abf)
  selected_summary_df <- final_summary_df %>%
    transmute(ProteinID, gene, olink_protein,
              PP.H0 = if_else(susie_available, coloc_SuSiE_PP.H0.abf, coloc_PP.H0.abf),
              PP.H1 = if_else(susie_available, coloc_SuSiE_PP.H1.abf, coloc_PP.H1.abf),
              PP.H2 = if_else(susie_available, coloc_SuSiE_PP.H2.abf, coloc_PP.H2.abf),
              PP.H3 = if_else(susie_available, coloc_SuSiE_PP.H3.abf, coloc_PP.H3.abf),
              PP.H4 = if_else(susie_available, coloc_SuSiE_PP.H4.abf, coloc_PP.H4.abf))
} else {
  selected_summary_df <- mediator_candidates
}
write_tsv(selected_summary_df, file.path(coloc_dirs$Results, "ColocalizationAnalysis_SelectedMethod_Summary_All_Proteins.txt"), na = "NA")
message("colocalization: ", nrow(mediator_candidates), " candidate proteins")
