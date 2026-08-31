# ========================================================
# Extract genome-wide significant SNPs for each mediator #
# ========================================================
bash MediationAnalysis_Metabolome/CLSA_SelectMetabolomeIVs-GWSSNPs.sh
bash MediationAnalysis_Metabolome/METSIM_SelectMetabolomeIVs-GWSSNPs.sh


# =======================================
# LD Clumping for Mediator IV Selection #
# =======================================
Rscript MediationAnalysis_Metabolome/CLSA_SelectMetabolomeIVs-LDclump.R
Rscript MediationAnalysis_Metabolome/METSIM_SelectMetabolomeIVs-LDclump.R
