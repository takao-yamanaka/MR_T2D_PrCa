library(TwoSampleMR)
library(dplyr)
library(magrittr)
library(vroom)

# Variable and directory settings
populations <- c("EUR", "EAS", "AFR", "AMR")
exposure <- "PrCa"


input_dir <- "Sumstats/PrCa/GWS_snps/"
IVs_output_dir <- "ReverseMR/IVs/"
exposure_output_dir <- "ReverseMR/ExposureData/"
plink_path <- "ReferenceData/plink_linux_x86_64_20241022/plink"


# LD clumping
for (pop in populations) {
  
  exp_GWS_snps_path <- paste0(input_dir, pop, "_", exposure, "_GWS_snps.txt")

  exp_GWS_snps <- vroom(exp_GWS_snps_path,
                        col_types = cols(
                            EA = col_character(),
                            NEA = col_character()))

  exp_GWS_snps %<>% 
    mutate(inverse_MLOG10P = 1/MLOG10P) %>%
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%   # Remove SNPs within MHC region(build38)
    filter(EAF > 0.01 | EAF < 0.99)   # Filter SNPs with MAF > 0.01
  
  exp_GWS_snps_MLOG10P <- format_data(exp_GWS_snps,
                                      snp_col = "SNP",
                                      beta_col = "beta",
                                      se_col = "se",
                                      effect_allele_col = "EA",
                                      other_allele_col = "NEA",
                                      eaf_col = "EAF",
                                      pval_col = "inverse_MLOG10P",  # Use -1/log10(P) as a proxy p-value to ensure proper IV extraction
                                      samplesize_col = "N")  
  

  exp_IVs <- clump_data(exp_GWS_snps_MLOG10P,
                        bfile = paste0("ReferenceData/1kg.v3/", pop),
                        plink_bin = plink_path)  # LD clump(r^2<0.001, ±10000kb)
  
  # Allele information for IVs
  exp_IVs %<>%
    select(SNP, EA = effect_allele.exposure, NEA = other_allele.exposure)
  
  # save IV list
  write.table(exp_IVs, file = file.path(IVs_output_dir, paste0(pop, "_", exposure, "IVs.txt")),
              sep='\t', quote=F, row.names=F)
  
  
  # Exposure data for IVs (correct p-values)
  exp_exp <- exp_GWS_snps %>% 
    filter(SNP %in% exp_IVs$SNP) %>%
    select(-inverse_MLOG10P)
  
  write.table(exp_exp, file = file.path(exposure_output_dir, paste0(pop, "_", exposure, "_ExposureData.txt")),
              sep='\t', quote=F, row.names=F)
   
}
