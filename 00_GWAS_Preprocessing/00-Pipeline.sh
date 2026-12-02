#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root

mkdir -p Sumstats/T2D/Original Sumstats/PrCa/Original Sumstats/T2D_SexStratified/Original \
         Sumstats/Proteome/UKBPPP_combined/Original ReferenceData/dbsnp ReferenceData/UKBPPP/rsid_annotation_files

# ====================
# GWAS data download
# ====================
# T2D (T2DGGI): EUR, EAS, AFA and HIS summary statistics (https://diagram-consortium.org/downloads.html)
#   -> Sumstats/T2D/Original/
# PrCa: EUR (GCST90274714) and EAS (GCST90274716) from the GWAS Catalog; AFR and AMR from the VA Million Veteran Program
#   (https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/)  -> Sumstats/PrCa/Original/
# T2D, sex-stratified:
#   EUR  DIAMANTE, males and females, unadjusted for BMI (Mahajan et al. 2018b; https://diagram-consortium.org/downloads.html)
#   EAS  AGEN, sex-specific, unadjusted for BMI
#        https://sphfiles.nus.edu.sg/PHG/other/human/AGEN/t2d-2019/T2D_M_Secondary.txt.gz (males), T2D_F_Secondary.txt.gz (females)
#   -> Sumstats/T2D_SexStratified/Original/
# Plasma proteins: UKB-PPP, combined ancestries (https://www.synapse.org/Synapse:syn51365308)
#   -> Sumstats/Proteome/UKBPPP_combined/Original/
# The remaining data sets are downloaded by the following scripts (aria2c is required):
#   bash 00_GWAS_Preprocessing/Download_T2D_BBJ_Sumstats.sh
#   bash 00_GWAS_Preprocessing/Download_PrCa_BBJ_Sumstats.sh
#   bash 00_GWAS_Preprocessing/Download_CardioMetabolic_Sumstats.sh
#   bash 00_GWAS_Preprocessing/Download_SexHormones_Sumstats.sh
#   bash 00_GWAS_Preprocessing/Download_CLSA_Metabolome_Sumstats.sh

# =========================
# Reference data download
# =========================
# dbSNP build 157, GRCh37 and GRCh38 (rsID assignment and liftover with GWASLab):
#   wget -P ReferenceData/dbsnp/ https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/GCF_000001405.25.gz{,.tbi}
#   wget -P ReferenceData/dbsnp/ https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz{,.tbi}
# rsID -> CHR:POS table of the GRCh38 VCF, used by Format_CardioMetabolic_Sumstats_2.py (GWASLab 3.6.3; about 1 h;
# https://cloufield.github.io/gwaslab/AssignCHRPOS/):
#   python -c 'import gwaslab as gl; gl.process_vcf_to_hfd5(vcf="ReferenceData/dbsnp/GCF_000001405.40.gz", chr_dict=gl.get_NC_to_number(build="38"))'
#   -> ReferenceData/dbsnp/GCF_000001405.40.gz.rsID_CHR_POS_groups_20000000.h5
# UKB-PPP rsID maps, chr1-22 (https://www.synapse.org/Synapse:syn51396727) -> ReferenceData/UKBPPP/rsid_annotation_files/
# UKB-PPP protein annotation olink_protein_map_3k_v1.tsv (https://www.synapse.org/Synapse:syn51396728) -> ReferenceData/UKBPPP/

# ====================
# Data preprocessing
# ====================
# 1. All summary statistics are reformatted to: SNP chr pos EA NEA EAF beta se pval N MLOG10P
#    (some data sets lack individual columns).
# 2. Only SNPs whose two alleles are A, C, G or T are kept.
# 3. Multi-allelic variants are excluded. For bi-allelic variants listed more than once, the first row is kept.
# 4. rsIDs are assigned with GWASLab from position and alleles (dbSNP build 157) when they are missing.
# 5. Data on GRCh37 are lifted over to GRCh38 with GWASLab.
# 6. -log10(P) is computed with mpmath, so that extremely small P values do not underflow.

# T2D (T2DGGI)
python 00_GWAS_Preprocessing/Format_T2D_Sumstats.py
# PrCa
python 00_GWAS_Preprocessing/Format_PrCa_EUR_EAS_Sumstats.py
python 00_GWAS_Preprocessing/Format_PrCa_AFR_AMR_Sumstats.py
# BioBank Japan (cohort subtraction)
python 00_GWAS_Preprocessing/Format_T2D_BBJ_Sumstats.py
python 00_GWAS_Preprocessing/Format_PrCa_BBJ_Sumstats.py
# T2D, sex-stratified
python 00_GWAS_Preprocessing/Format_T2D_DIAMANTE_Sumstats.py
python 00_GWAS_Preprocessing/Format_T2D_AGEN_Sumstats.py
# Cardiometabolic traits (incl. correction of 11 UK Biobank files whose effect and other alleles are swapped)
python 00_GWAS_Preprocessing/Format_CardioMetabolic_Sumstats_1.py
python 00_GWAS_Preprocessing/Format_CardioMetabolic_Sumstats_2.py
bash   00_GWAS_Preprocessing/Correct_CardioMetabolic_SwappedAlleles.sh
# Sex hormone-related traits
python 00_GWAS_Preprocessing/Format_SexHormones_Sumstats.py
# Plasma proteins (UKB-PPP) and metabolites (CLSA)
python 00_GWAS_Preprocessing/Format_UKBPPP_Proteome_Sumstats.py
python 00_GWAS_Preprocessing/Format_CLSA_Metabolome_Sumstats.py
