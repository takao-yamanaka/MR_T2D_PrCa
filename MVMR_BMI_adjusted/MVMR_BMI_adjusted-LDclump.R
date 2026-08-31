library(TwoSampleMR)
library(dplyr)
library(magrittr)
library(vroom)

# Variable and directory settings
populations <- c("EUR", "EAS", "AFR", "AMR")


input_dir <- "Sumstats/Common_T2D_BMI"
IVs_output_dir <- "MVMR_BMI_adjusted/IVs"
exposure_output_dir <- "MVMR_BMI_adjusted/ExposureData"
plink_path <- "ReferenceData/plink_linux_x86_64_20241022/plink"


# LD clumping
for (pop in populations) {
  
  T2D_GWS_snps_path <- file.path(input_dir, "GWS_SNPs", paste0(pop, "_T2D_GWS_common_snps.txt"))
  BMI_GWS_snps_path <- file.path(input_dir, "GWS_SNPs", paste0(pop, "_BMI_GWS_common_snps.txt"))

  T2D_common_snps_path <- file.path(input_dir, "Processed", paste0(pop, "_T2DGWAS_common_snps.txt.gz"))
  BMI_common_snps_path <- file.path(input_dir, "Processed", paste0(pop, "_BMIGWAS_common_snps.txt.gz"))

  T2D_common_snps <- vroom(T2D_common_snps_path,
                            col_types = cols(
                                EA = col_character(),
                                NEA = col_character()))

  BMI_common_snps <- vroom(BMI_common_snps_path,
                            col_types = cols(
                                EA = col_character(),
                                NEA = col_character()))
                                

  T2D_GWS_snps <- vroom(T2D_GWS_snps_path,
                          col_types = cols(
                            EA = col_character(),
                            NEA = col_character()))

  T2D_GWS_snps %<>%
    mutate(inverse_MLOG10P = 1/MLOG10P) %>% 
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%   # Remove SNPs within MHC region(build38)
    filter(EAF > 0.01 & EAF < 0.99)  # Filter SNPs with MAF > 0.01
  
  BMI_GWS_snps <- vroom(BMI_GWS_snps_path,
                          col_types = cols(
                            EA = col_character(),
                            NEA = col_character()))

  BMI_GWS_snps %<>%
    mutate(inverse_MLOG10P = 1/MLOG10P) %>% 
    filter(!(chr == 6 & pos >= 28510120 & pos <= 33480577)) %>%   # Remove SNPs within MHC region(build38)
    filter(EAF > 0.01 & EAF < 0.99)  # Filter SNPs with MAF > 0.01
  

  T2D_GWS_snps_MLOG10P <- format_data(T2D_GWS_snps,
                                       snp_col = "SNP",
                                       beta_col = "beta",
                                       se_col = "se",
                                       effect_allele_col = "EA",
                                       other_allele_col = "NEA",
                                       eaf_col = "EAF",
                                       pval_col = "inverse_MLOG10P")  # Use -1/log10(P) as a proxy p-value to ensure proper IV extraction

                    
  BMI_GWS_snps_MLOG10P <- format_data(BMI_GWS_snps,
                                       snp_col = "SNP",
                                       beta_col = "beta",
                                       se_col = "se",
                                       effect_allele_col = "EA",
                                       other_allele_col = "NEA",
                                       eaf_col = "EAF",
                                       pval_col = "inverse_MLOG10P")  # Use -1/log10(P) as a proxy p-value to ensure proper IV extraction


  T2D_GWS_snps_MLOG10P$exp <- "T2D"
  BMI_GWS_snps_MLOG10P$exp <- "BMI"


  combined_GWS_snps_MLOG10P <- bind_rows(T2D_GWS_snps_MLOG10P, BMI_GWS_snps_MLOG10P)

  combined_GWS_snps_MLOG10P_minP <- combined_GWS_snps_MLOG10P %>%
    group_by(SNP) %>%
    slice_min(order_by = pval.exposure, n = 1, with_ties = FALSE) %>%
    ungroup()

  combined_GWS_snps_MLOG10P_minP$exposure <- "MVMR"
  combined_GWS_snps_MLOG10P_minP$id.exposure <- "MVMR"


  MVMR_IVs <- clump_data(combined_GWS_snps_MLOG10P_minP,
                        bfile = paste0("ReferenceData/1kg.v3/", pop),
                        plink_bin = plink_path)  # LD clump(r^2<0.001, ±10000kb)
  
  # Allele information for IVs
  IVs_info <- MVMR_IVs %>%
    select(SNP, EA = effect_allele.exposure, NEA = other_allele.exposure)
  
  # save IV list
  write.table(IVs_info, file = file.path(IVs_output_dir, paste0(pop, "_MVMR_IVs.txt")),
              sep='\t', quote=F, row.names=F)
  
  
  # Exposure data for IVs (correct p-values)
  MVMR_IVs %<>% select(SNP, exposure = exp, EA = effect_allele.exposure, NEA = other_allele.exposure)

  T2D_exp <- inner_join(MVMR_IVs, T2D_common_snps, by = "SNP", suffix = c("_MVMR", "_T2D")) 
  BMI_exp <- inner_join(MVMR_IVs, BMI_common_snps, by = "SNP", suffix = c("_MVMR", "_BMI")) 


  T2D_exp_harmonised <- T2D_exp %>%
    mutate(
      beta = case_when(
        (EA_MVMR == NEA_T2D) & (NEA_MVMR == EA_T2D) ~ -beta,
        TRUE ~ beta
      ),
      
      EAF = case_when(
        (EA_MVMR == NEA_T2D) & (NEA_MVMR == EA_T2D) ~ 1 - EAF,
        TRUE ~ EAF
      )
    ) %>%
    select(SNP, chr, pos, exposure, EA_MVMR, NEA_MVMR, EAF_T2D = EAF, beta_T2D = beta, se_T2D = se, pval_T2D = pval)


  BMI_exp_harmonised <- BMI_exp %>%
    mutate(
      beta = case_when(
        (EA_MVMR == NEA_BMI) & (NEA_MVMR == EA_BMI) ~ -beta,
        TRUE ~ beta
      ),
      
      EAF = case_when(
        (EA_MVMR == NEA_BMI) & (NEA_MVMR == EA_BMI) ~ 1 - EAF,
        TRUE ~ EAF
      )
    ) %>%
    select(SNP, chr, pos, EA_MVMR, NEA_MVMR, EAF_BMI = EAF, beta_BMI = beta, se_BMI = se, pval_BMI = pval)



  MVMR_exp <- full_join(T2D_exp_harmonised, BMI_exp_harmonised, by = c("SNP", "chr", "pos", "EA_MVMR", "NEA_MVMR"))
  
  
  write.table(MVMR_exp, file = file.path(exposure_output_dir, paste0(pop, "_ExposureData.txt")),
              sep='\t', quote=F, row.names=F)
   
}
