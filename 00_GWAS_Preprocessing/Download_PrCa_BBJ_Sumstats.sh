original_sumstats_dir="Sumstats/PrCa_BBJ/Original"
mkdir -p $original_sumstats_dir


# Download GWAS summary statistics
aria2c -x 16 -s 16 -c \
    -d $original_sumstats_dir \
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90269001-GCST90270000/GCST90269956/harmonised/GCST90269956.h.tsv.gz"

