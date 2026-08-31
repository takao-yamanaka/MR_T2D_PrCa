library(vroom)
library(tidyverse)

# Variable and directory settings
populations <- c("EUR", "EAS")

analysis_dir <- "MR_Exclude_SexHetIVs"
T2DGGI_IVs_dir <- file.path(analysis_dir, "Sumstats_T2DGGI_IVs")
metal_results_dir <- file.path(analysis_dir, "METAL")
results_dir <- file.path(analysis_dir, "Results")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)


# ===================================================
# Plotting Male vs. Female Effect Sizes of T2D GWAS #
# ===================================================
for (pop in populations) {

    # Combine sex-stratified GWAS summary statistics of T2DGGI IVs
    male_file <- file.path(T2DGGI_IVs_dir, paste0(pop, "_Male_T2DGGI_IVs.txt"))
    female_file <- file.path(T2DGGI_IVs_dir, paste0(pop, "_Female_T2DGGI_IVs.txt"))

    male_dat <- vroom(male_file)
    female_dat <- vroom(female_file)

    combined_dat <- inner_join(male_dat, female_dat, by = c("SNP", "chr", "pos", "EA", "NEA"), suffix = c("_Male", "_Female"))

    # Add matal result data
    metal_result_file <- file.path(metal_results_dir, paste0(pop, "_T2DGGI_IVs_Sex_Meta_1.txt"))
    metal_result <- vroom(metal_result_file) %>%
        rename(SNP = MarkerName, EA = Allele1, NEA = Allele2, beta_Meta = Effect, se_Meta = StdErr, pval_Meta = `P-value`) %>%
        select(SNP, EA, NEA, beta_Meta, se_Meta, pval_Meta, HetISq, HetChiSq, HetDf, HetPVal) %>%
        mutate(EA = toupper(EA), NEA = toupper(NEA))

    combined_dat <- inner_join(combined_dat, metal_result, by = c("SNP", "EA", "NEA")) %>%
        arrange(SNP)


    combined_file <- file.path(T2DGGI_IVs_dir, paste0(pop, "_Male_Female_Meta_Combined.txt"))
    write_tsv(combined_dat, file = combined_file)




    # Add a column to specify color based on HetPVal.
    combined_dat <- combined_dat %>%
        mutate(SexHeterogeneity = factor(
            ifelse(HetPVal < 0.05, "Significant", "Not Significant"),
            levels = c("Significant", "Not Significant")
        ))

    pop_full_name <- ifelse(pop == "EUR", "European", "East Asian")
    n_snps <- nrow(combined_dat)
    title_text <- paste0(pop_full_name, ": ", n_snps, " SNPs")
  

    max_abs_beta <- max(abs(c(combined_dat$beta_Male, combined_dat$beta_Female)), na.rm = TRUE)
    plot_limit <- max_abs_beta * 1.05


    ggplot(combined_dat, aes(x = beta_Male, y = beta_Female, color = SexHeterogeneity)) + 
        geom_errorbarh(aes(xmin = beta_Male - se_Male, xmax = beta_Male + se_Male), height = 0, alpha = 0.4) +
        geom_errorbar(aes(ymin = beta_Female - se_Female, ymax = beta_Female + se_Female), width = 0, alpha = 0.4) +
        geom_point(size = 1, alpha = 0.4) +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
        
        # Assign "red" if HetPVal < 0.05, otherwise "black".
        scale_color_manual(
            name = NULL,
            values = c("Significant" = "red", "Not Significant" = "black"),
            labels = c("Significant" = "SNP with significant sex heterogeneity\n(P-value for sex heterogeneity < 0.05)"),
            breaks = c("Significant")
        ) +

        labs(
            title = title_text,
            x = "SNP-T2D effect (β_XG) in males",
            y = "SNP-T2D effect (β_XG) in females",
        ) +
        theme_bw() +
        theme(
            plot.title = element_text(size = 22, face = "bold", hjust = 0),
            axis.title = element_text(size = 18, color = "black"),
            axis.text = element_text(size = 16, color = "black"),
            panel.border = element_rect(color = "black", linewidth = 1),
            legend.text = element_text(size = 14),
            legend.position = c(0.98, 0.02), 
            legend.justification = c(1, 0),
            legend.background = element_rect(fill = alpha("white", 0.7), color = NA) 
        ) +
        coord_fixed(xlim = c(-plot_limit, plot_limit), ylim = c(-plot_limit, plot_limit))

    ggsave(file.path(results_dir, paste0(pop, "_T2DGGI_IVs_SexStratified_BetaComparisonPlot.png")))
}


