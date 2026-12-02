METASUBTRACT_DIR="07_ReverseMR_CohortSubtraction/MetaSubtract"

mkdir -p $METASUBTRACT_DIR

# T2D
# EAS GWAS meta-analysis
zcat Sumstats/T2D/Processed/EAS_T2DGWAS_processed.txt.gz | \
awk 'BEGIN{OFS="\t"} \
NR==1{print "SNP","chr","pos","EFFECTALLELE","OTHERALLELE","beta","se","EAF","pval"; next} \
{print $1, $2, $3, $4, $5, $7, $8, $6, $9}' |gzip > "${METASUBTRACT_DIR}/T2D_EASMeta_GWAS_MetaSubtractInput.txt.gz"

# BBJ GWAS
zcat Sumstats/T2D_BBJ/Processed/BBJ_T2DGWAS_processed.txt.gz | \
awk 'BEGIN{OFS="\t"} \
NR==1{print "SNP","chr","pos","EFFECTALLELE","OTHERALLELE","beta","se","EAF","pval"; next} \
{print $1, $2, $3, $4, $5, $7, $8, $6, $9}' |gzip > "${METASUBTRACT_DIR}/T2D_BBJ_GWAS_MetaSubtractInput.txt.gz"


# PrCa
# EAS GWAS meta-analysis
zcat Sumstats/PrCa/Processed/EAS_PrCaGWAS_processed.txt.gz | \
awk 'BEGIN{OFS="\t"} \
NR==1{print "SNP","chr","pos","EFFECTALLELE","OTHERALLELE","beta","se","EAF","pval"; next} \
{print $1, $2, $3, $4, $5, $7, $8, $6, $9}' |gzip > "${METASUBTRACT_DIR}/PrCa_EASMeta_GWAS_MetaSubtractInput.txt.gz"

# BBJ GWAS
zcat Sumstats/PrCa_BBJ/Processed/BBJ_PrCaGWAS_processed.txt.gz | \
awk 'BEGIN{OFS="\t"} \
NR==1{print "SNP","chr","pos","EFFECTALLELE","OTHERALLELE","beta","se","EAF","pval"; next} \
{print $1, $2, $3, $4, $5, $7, $8, $6, $9}' |gzip > "${METASUBTRACT_DIR}/PrCa_BBJ_GWAS_MetaSubtractInput.txt.gz"

