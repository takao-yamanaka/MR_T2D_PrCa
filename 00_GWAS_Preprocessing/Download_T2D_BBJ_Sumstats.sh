original_sumstats_dir="Sumstats/T2D_BBJ/Original"
mkdir -p $original_sumstats_dir


# Download GWAS summary statistics
aria2c -x 16 -s 16 -c \
    -d $original_sumstats_dir \
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018706/harmonised/GCST90018706.h.tsv.gz"

