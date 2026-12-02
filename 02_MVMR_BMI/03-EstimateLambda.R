library(data.table)
library(mr.simss)   # installed from GitHub (see README)

# ==============================================================================
# Estimate lambda: the correlation between the T2D and BMI GWAS estimation
# errors that arises from sample overlap between the two exposure GWAS
#
#   lambda = n_overlap * rho / sqrt(n_T2D * n_BMI)
#
# lambda is the value to pass to MVMR::phenocov_mvmr() as `pcor`, as the MVMR
# vignette "Estimating phenotypic correlations" recommends.
#
# Method (Forde, Hemani & Ferguson 2026, PLOS Genet 22(5): e1011949):
# keep SNPs with |z| < z_threshold for BOTH traits (approximately null SNPs),
# treat their (z_T2D, z_BMI) pairs as bivariate normal with correlation lambda,
# truncated to the square [-z_threshold, z_threshold]^2, and maximise the
# truncated likelihood over lambda in (-1, 1) with mr.simss::est_lambda(). The
# SNPs are not LD-pruned, as the method's authors recommend.
#
# Usage: Rscript 02_MVMR_BMI/03-EstimateLambda.R [mvmr_dir]
#        (mvmr_dir defaults to "02_MVMR_BMI"; output goes to <mvmr_dir>/Results)
# ==============================================================================

# --- Settings ---
args <- commandArgs(trailingOnly = TRUE)
mvmr_dir <- if (length(args) >= 1) args[1] else "02_MVMR_BMI"
results_dir <- file.path(mvmr_dir, "Results")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

sumstats_dir <- "02_MVMR_BMI/CommonSNPs"
populations  <- c("EUR", "EAS", "AFR", "AMR")
z_threshold  <- 0.5    # same default as mr.simss::est_lambda()
maf_min      <- 0.01   # drop rare variants in either GWAS


estimator <- paste0("mr.simss::est_lambda (v", packageVersion("mr.simss"), ")")
cat("Estimator:", estimator, "\n")


# --- Main Loop ---
read_sumstats <- function(path) {
    fread(
        cmd = paste("zcat", shQuote(path)),
        select = c("SNP", "EA", "NEA", "EAF", "beta", "se"),
        colClasses = list(character = c("SNP", "EA", "NEA"))
    )
}

all_results <- list()

for (pop in populations) {

    cat("=== ", pop, " ===\n", sep = "")

    t2d <- read_sumstats(file.path(sumstats_dir, paste0(pop, "_T2DGWAS_common_snps.txt.gz")))
    bmi <- read_sumstats(file.path(sumstats_dir, paste0(pop, "_BMIGWAS_common_snps.txt.gz")))

    # Match on SNP ID + unordered allele pair (keeps multi-allelic sites apart)
    t2d[, key := paste(SNP, pmin(EA, NEA), pmax(EA, NEA), sep = "_")]
    bmi[, key := paste(SNP, pmin(EA, NEA), pmax(EA, NEA), sep = "_")]
    t2d <- t2d[!duplicated(key) & !(key %in% key[duplicated(key)])]
    bmi <- bmi[!duplicated(key) & !(key %in% key[duplicated(key)])]

    dat <- merge(
        t2d[, .(key, SNP, EA_T2D = EA, EAF_T2D = EAF, beta_T2D = beta, se_T2D = se)],
        bmi[, .(key, EA_BMI = EA, EAF_BMI = EAF, beta_BMI = beta, se_BMI = se)],
        by = "key"
    )
    n_merged <- nrow(dat)

    # Align BMI to the T2D effect allele
    flip <- dat$EA_BMI != dat$EA_T2D
    dat[flip, `:=`(beta_BMI = -beta_BMI, EAF_BMI = 1 - EAF_BMI)]

    # QC: finite estimates, positive SEs, MAF >= maf_min in both GWAS
    dat <- dat[
        is.finite(beta_T2D) & is.finite(se_T2D) & se_T2D > 0 &
        is.finite(beta_BMI) & is.finite(se_BMI) & se_BMI > 0 &
        pmin(EAF_T2D, 1 - EAF_T2D) >= maf_min &
        pmin(EAF_BMI, 1 - EAF_BMI) >= maf_min
    ]

    lambda_input <- data.frame(
        SNP = dat$SNP,
        beta.exposure = dat$beta_T2D, se.exposure = dat$se_T2D,
        beta.outcome  = dat$beta_BMI, se.outcome  = dat$se_BMI
    )

    n_null <- sum(
        abs(dat$beta_T2D / dat$se_T2D) < z_threshold &
        abs(dat$beta_BMI / dat$se_BMI) < z_threshold
    )

    lambda <- est_lambda(lambda_input, z.threshold = z_threshold)

    cat(sprintf("  merged SNPs = %d, after QC = %d, null SNPs (|z| < %.1f in both) = %d, lambda = %.4f\n",
                n_merged, nrow(dat), z_threshold, n_null, lambda))

    all_results[[pop]] <- data.table(
        Population  = pop,
        lambda      = lambda,
        n_snps_qc   = nrow(dat),
        n_null_snps = n_null,
        z_threshold = z_threshold,
        maf_min     = maf_min,
        estimator   = estimator
    )

    rm(t2d, bmi, dat, lambda_input); invisible(gc())
}

# --- Save ---
out_file <- file.path(results_dir, "T2D_BMI_Lambda.txt")
fwrite(rbindlist(all_results), out_file, sep = "\t")
cat("Saved:", out_file, "\n")
