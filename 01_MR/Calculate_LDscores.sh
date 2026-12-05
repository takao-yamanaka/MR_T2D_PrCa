mkdir -p ReferenceData/1kg.v3_ldsc

# Download genetic map
aria2c -x 16 -s 16 -c -d ReferenceData/ "https://mathgen.stats.ox.ac.uk/impute/1000GP_Phase3.tgz"
tar -xvzf ReferenceData/1000GP_Phase3.tgz -C ReferenceData/

# Fill in the cM column of .bim file
for pop in EUR EAS AFR AMR; do
    mkdir -p ReferenceData/1kg.v3_with_cms/$pop

    for chr in {1..22}; do
        ReferenceData/plink_linux_x86_64_20241022/plink --bfile ReferenceData/1kg.v3/$pop --cm-map ReferenceData/1000GP_Phase3/genetic_map_chr@_combined_b37.txt --chr $chr --make-bed --out ReferenceData/1kg.v3_with_cms/$pop/$chr
    done

done


# Download hapmap3 SNPs list
aria2c -x 16 -s 16 -c -d ReferenceData/1kg.v3_ldsc/ "https://zenodo.org/records/10515792/files/hm3_no_MHC.list.txt?download=1"

# Calculate LD scores
for pop in EUR EAS AFR AMR; do
    mkdir -p ReferenceData/1kg.v3_ldsc/$pop

    for chr in {1..22};do

        conda run -n ldsc python "${LDSC_DIR:-$HOME/ldsc}/ldsc.py" \
            --bfile ReferenceData/1kg.v3_with_cms/$pop/$chr \
            --l2 \
            --ld-wind-cm 1 \
            --extract ReferenceData/1kg.v3_ldsc/hm3_no_MHC.list.txt \
            --out ReferenceData/1kg.v3_ldsc/$pop/$chr

    done
done

