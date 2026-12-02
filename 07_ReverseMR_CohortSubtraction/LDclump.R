library(TwoSampleMR)
library(dplyr)
library(magrittr)
library(vroom)

# Variable and directory settings
populations <- c("EAS")
exposure <- "PrCa"


input_dir <- "07_ReverseMR_CohortSubtraction/GWS_SNPs/"
IVs_output_dir <- "07_ReverseMR_CohortSubtraction/IVs/"
exposure_output_dir <- "07_ReverseMR_CohortSubtraction/ExposureData/"
plink_path <- "ReferenceData/plink_linux_x86_64_20241022/plink"


# LD clumping
for (pop in populations) {

  exp_GWS_snps_path <- paste0(input_dir, pop, "Meta_minus_BBJ_corrected_", exposure, "_GWS_snps.txt")

  exp_GWS_snps <- vroom(exp_GWS_snps_path,
                        col_types = cols(
                            EA = col_character(),
                            NEA = col_character()))

  exp_GWS_snps %<>%
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%   # Remove SNPs within MHC region(build38)
    filter(EAF > 0.01 & EAF < 0.99)    # Filter SNPs with MAF > 0.01

  exp_GWS_snps_MLOG10P <- format_data(exp_GWS_snps,
                                      snp_col = "SNP",
                                      beta_col = "beta",
                                      se_col = "se",
                                      effect_allele_col = "EA",
                                      other_allele_col = "NEA",
                                      eaf_col = "EAF",
                                      pval_col = "pval")


  exp_IVs <- clump_data(exp_GWS_snps_MLOG10P,
                        bfile = paste0("ReferenceData/1kg.v3/", pop),
                        plink_bin = plink_path)  # LD clump(r^2<0.001, ±10000kb)

  # Allele information for IVs
  exp_IVs %<>%
    select(SNP, EA = effect_allele.exposure, NEA = other_allele.exposure)

  # save IV list
  write.table(exp_IVs, file = file.path(IVs_output_dir, paste0(pop, "Meta_minus_BBJ_corrected_", exposure, "IVs.txt")),
              sep='\t', quote=F, row.names=F)


  # Exposure data for IVs (correct p-values)
  exp_exp <- exp_GWS_snps %>%
    filter(SNP %in% exp_IVs$SNP)

  write.table(exp_exp, file = file.path(exposure_output_dir, paste0(pop, "Meta_minus_BBJ_corrected_", exposure, "_ExposureData.txt")),
              sep='\t', quote=F, row.names=F)

}
