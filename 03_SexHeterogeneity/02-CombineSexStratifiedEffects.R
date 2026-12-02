library(vroom)
library(tidyverse)

# Variable and directory settings
populations <- c("EUR", "EAS")

analysis_dir <- "03_SexHeterogeneity"
T2DGGI_IVs_dir <- file.path(analysis_dir, "Sumstats_T2DGGI_IVs")
metal_results_dir <- file.path(analysis_dir, "METAL")
results_dir <- file.path(analysis_dir, "Results")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)


# ===================================================
# Combine male and female SNP-T2D effects of the IVs #
# ===================================================
for (pop in populations) {

    # Combine sex-stratified GWAS summary statistics of T2DGGI IVs
    male_file <- file.path(T2DGGI_IVs_dir, paste0(pop, "_Male_T2DGGI_IVs.txt"))
    female_file <- file.path(T2DGGI_IVs_dir, paste0(pop, "_Female_T2DGGI_IVs.txt"))

    male_dat <- vroom(male_file)
    female_dat <- vroom(female_file)

    combined_dat <- inner_join(male_dat, female_dat, by = c("SNP", "chr", "pos", "EA", "NEA"), suffix = c("_Male", "_Female"))

    # Add METAL results
    metal_result_file <- file.path(metal_results_dir, paste0(pop, "_T2DGGI_IVs_Sex_Meta_1.txt"))
    # P values are read as text: METAL reports values below the double-precision range (P < 1e-308), which R cannot represent
    metal_result <- vroom(metal_result_file, col_types = cols(`P-value` = col_character())) %>%
        rename(SNP = MarkerName, EA = Allele1, NEA = Allele2, beta_Meta = Effect, se_Meta = StdErr, pval_Meta = `P-value`) %>%
        select(SNP, EA, NEA, beta_Meta, se_Meta, pval_Meta, HetISq, HetChiSq, HetDf, HetPVal) %>%
        mutate(EA = toupper(EA), NEA = toupper(NEA))

    combined_dat <- inner_join(combined_dat, metal_result, by = c("SNP", "EA", "NEA")) %>%
        arrange(SNP)


    combined_file <- file.path(T2DGGI_IVs_dir, paste0(pop, "_Male_Female_Meta_Combined.txt"))
    write_tsv(combined_dat, file = combined_file)
}
