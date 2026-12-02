# LD clumping of the cis-pQTLs (MAF > 1%, MHC removed, r2 < 0.001, 10 Mb, 1000 Genomes EUR)
library(TwoSampleMR)
library(dplyr)
library(magrittr)
library(vroom)

# =================================
# Variable and directory settings #
# =================================
base_dir <- Sys.getenv("MR_BASE", "10_TwoStepMR_Proteins")
input_dir <- Sys.getenv("GWS_DIR", "10_TwoStepMR_Proteins/GWS_SNPs")
IVs_output_dir <- file.path(base_dir, "IVs")
exposure_output_dir <- file.path(base_dir, "ExposureData")

plink_path <- "ReferenceData/plink_linux_x86_64_20241022/plink"

dir.create(IVs_output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(exposure_output_dir, showWarnings = FALSE, recursive = TRUE)

# Input files list (optionally one chunk of it: Rscript <script> <chunk_index> <n_chunks>)
input_files <- list.files(input_dir,
                          pattern = "_GWS_snps\\.txt$",
                          full.names = TRUE)
chunk_args <- commandArgs(trailingOnly = TRUE)
if (length(chunk_args) == 2) {
  input_files <- input_files[(seq_along(input_files) - 1L) %% as.integer(chunk_args[2]) == as.integer(chunk_args[1])]
}


# =============
# LD clumping #
# =============
for (input_file in input_files) {

  exposure <- sub("_GWS_snps\\.txt$", "", basename(input_file))

  # Exposure data
  exp_GWS_snps <- vroom(input_file,
                        col_types = cols(
                          SNP = col_character(),
                          EA = col_character(),
                          NEA = col_character(),
                          pval = col_character(),
                          .default = col_guess()),
                        show_col_types = FALSE)

  exp_GWS_snps %<>%
    mutate(inverse_MLOG10P = 1/MLOG10P) %>%
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%   # Remove SNPs within MHC region(build38)
    filter(MAF > 0.01)   # MAF > 0.01

  # Perform LD clumping if at least one SNP remains after filtering
  if (nrow(exp_GWS_snps) > 0) {

    exp_GWS_snps_MLOG10P <- format_data(exp_GWS_snps,
                                        snp_col = "SNP",
                                        beta_col = "beta",
                                        se_col = "se",
                                        effect_allele_col = "EA",
                                        other_allele_col = "NEA",
                                        eaf_col = "EAF",
                                        pval_col = "inverse_MLOG10P",
                                        samplesize_col = "N")  # Use -1/log10(P) as a proxy p-value to ensure proper IV extraction

    tryCatch( {
      exp_IVs <- clump_data(exp_GWS_snps_MLOG10P,
                            bfile = "ReferenceData/1kg.v3/EUR",
                            plink_bin = plink_path)  # LD clump(r^2<0.001, ±10000kb)

      # Allele information for IVs
      exp_IVs %<>%
        select(SNP, EA = effect_allele.exposure, NEA = other_allele.exposure)

      # save IV list
      write.table(exp_IVs, file = file.path(IVs_output_dir, paste0(exposure, "_IVs.txt")),
                  sep='\t', quote=F, row.names=F)

      # Exposure data for IVs (correct p-values)
      exp_exp <- exp_GWS_snps %>%
        filter(SNP %in% exp_IVs$SNP) %>%
        select(-inverse_MLOG10P)

      write.table(exp_exp, file = file.path(exposure_output_dir, paste0(exposure, "_ExposureData.txt")),
                  sep='\t', quote=F, row.names=F)

    }, error = function(e) {
        print(paste("no clumped data for", exposure))
        print(paste("error :", e$message))
    })

  }
}
