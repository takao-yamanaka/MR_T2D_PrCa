mkdir -p MediationAnalysis_Proteome/deCODE/ReferenceData
mkdir -p MediationAnalysis_Proteome/UKBPPP/ReferenceData
mkdir -p MediationAnalysis_Proteome/Fenland/ReferenceData


# =====================================================
# Instrumental Variable Selection for deCODE Proteins #
# =====================================================
# 1. Download Supplementary Tables from the paper:
# "Egil Ferkingstad, et al. Large-scale integration of the plasma proteome with genetics and disease.
# Nature Genetics. 2021 Dec 02;53:1712-1721."
# wget -O "MediationAnalysis_Proteome/deCODE/ReferenceData/NatureGenet_EgilFerkingstad_2021_SupplementaryTables.xlsx" \
#    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-021-00978-w/MediaObjects/41588_2021_978_MOESM4_ESM.xlsx"

# 2. Generate a list of gene start positions for deCODE proteins
# For each protein, we mapped the SomaScan SeqID to the corresponding Ensembl ID and retrieved the gene start positions associated with those Ensembl IDs using the biomaRt package.
Rscript MediationAnalysis_Proteome/deCODE_SelectProteomeIVs-GetGeneStartPosition.R 

# 3. Extract genome-wide significant SNPs (p < 5e-08) within the cis region (±1 Mb from the gene start site) of each protein
bash MediationAnalysis_Proteome/deCODE_SelectProteomeIVs-CisGWSSNPs.sh

# 4. Instrumental variables were selected by LD clumping (10Mb window, r^2 < 0.001) genome-wide significant SNPs in the cis region
Rscript MediationAnalysis_Proteome/deCODE_SelectProteomeIVs-LDclump.R


# =====================================================
# Instrumental Variable Selection for UKBPPP Proteins #
# =====================================================
# 1. Download "olink_protein_map_3k_v1.tsv" from "https://www.synapse.org/Synapse:syn51396728" and save it to "MediationAnalysis_Proteome/UKBPPP/ReferenceData/".

# 2. Extract genome-wide significant SNPs (p < 5e-08) within the cis region (±1 Mb from the gene start site) of each protein
bash MediationAnalysis_Proteome/UKBPPP_SelectProteomeIVs-CisGWSSNPs.sh

# 3. Instrumental variables were selected by LD clumping (10Mb window, r^2 < 0.001) genome-wide significant SNPs in the cis region
Rscript MediationAnalysis_Proteome/UKBPPP_SelectProteomeIVs-LDclump.R


# ======================================================
# Instrumental Variable Selection for Fenland Proteins #
# ======================================================
# 1. Download "somamer.mapping.csv" from "https://www.synapse.org/Synapse:syn53008640" and save it to "MediationAnalysis_Proteome/Fenland/ReferenceData/".

# 2. Generate a list of gene start positions for Fenland proteins
# For each protein, we mapped the SomaScan SeqID to the corresponding Ensembl ID and retrieved the gene start positions associated with those Ensembl IDs using the biomaRt package.
Rscript MediationAnalysis_Proteome/Fenland_SelectProteomeIVs-GetGeneStartPosition.R 

# 3. Extract genome-wide significant SNPs (p < 5e-08) within the cis region (±1 Mb from the gene start site) of each protein
bash MediationAnalysis_Proteome/Fenland_SelectProteomeIVs-CisGWSSNPs.sh

# 4. Instrumental variables were selected by LD clumping (10Mb window, r^2 < 0.001) genome-wide significant SNPs in the cis region
Rscript MediationAnalysis_Proteome/Fenland_SelectProteomeIVs-LDclump.R
