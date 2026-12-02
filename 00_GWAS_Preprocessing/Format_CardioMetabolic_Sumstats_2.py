import gwaslab as gl
import os
import shutil


# ==========
# Settings #
# ==========
input_dir = "Sumstats/CardioMetabolic/Processed/Formatted"
output_dir = "Sumstats/CardioMetabolic/Processed/Final"
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

# Reference VCF data from dbSNP (Build 157)
ref_chrpos = "ReferenceData/dbsnp/GCF_000001405.40.gz.rsID_CHR_POS_groups_20000000.h5"
ref_rsid_vcf = "ReferenceData/dbsnp/GCF_000001405.25.gz"

# List of files requiring additional processing with GWASlab
need_liftover_files = [
    "EUR_GFAT_GWAS_formatted.txt.gz",
    "EUR_VAT_GWAS_formatted.txt.gz",
    "EUR_ASAT_GWAS_formatted.txt.gz",
    "EUR_BW_GWAS_formatted.txt.gz"
]

need_chrpos_files = [
    "EUR_BMI_GWAS_formatted.txt.gz",
    "EUR_WHR_GWAS_formatted.txt.gz"
]

need_rsid_liftover_files = [
    "EUR_PI_GWAS_formatted.txt.gz",
    "EUR_ISI_GWAS_formatted.txt.gz",
    "EUR_IFC_GWAS_formatted.txt.gz"
]

# Files that do not require additional processing
all_files_input_dir = os.listdir(input_dir)
exclude_set = set(
    [f.strip() for f in need_liftover_files] +
    [f.strip() for f in need_chrpos_files] +
    [f.strip() for f in need_rsid_liftover_files]
)

remaining_files = list(set(all_files_input_dir) - exclude_set)



# ==========================
# Files requiring liftOver #
# ==========================
for filename in need_liftover_files:

    input_file = os.path.join(input_dir, filename)
    ID = filename[:-len("_GWAS_formatted.txt.gz")]
    output_filename = f"{ID}.txt.gz"
    output_filepath = os.path.join(output_dir, output_filename)

    if os.path.exists(output_filepath):
        print(f"Skipping {output_filename}, output already exists: {output_filepath}")
        continue

    sumstats = gl.Sumstats(input_file,
                            rsid="SNP", chrom="chr", pos="pos", ea="EA", nea="NEA",
                            eaf="EAF", beta="beta", se="se",
                            p="pval", mlog10p="MLOG10P",
                            build="19")         # Specify genome build (GRCh37)

    sumstats.basic_check()

    sumstats.liftover(n_cores=50,
                        from_build="19",
                        to_build="38",
                        remove=True)


    # Prepare the final DataFrame for output
    temp_df = sumstats.data.rename(columns={
        'rsID': 'SNP', 'CHR': 'chr', 'POS': 'pos', 'EA': 'EA', 'NEA': 'NEA',
        'EAF': 'EAF', 'BETA': 'beta', 'SE': 'se', 'P': 'pval', 'MLOG10P': 'MLOG10P'
    })


    # Select and order output columns
    output_cols = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'MLOG10P']
    temp_df = temp_df[output_cols]

    # Save to a gzip-compressed tab-delimited file.
    temp_df.to_csv(output_filepath, sep='\t', index=False, compression='gzip', na_rep='NA')



# ===================================
# Files requiring assigning chr/pos #
# ===================================
for filename in need_chrpos_files:

    input_file = os.path.join(input_dir, filename)
    ID = filename[:-len("_GWAS_formatted.txt.gz")]
    output_filename = f"{ID}.txt.gz"
    output_filepath = os.path.join(output_dir, output_filename)

    if os.path.exists(output_filepath):
        print(f"Skipping {output_filename}, output already exists: {output_filepath}")
        continue


    sumstats = gl.Sumstats(input_file,
                           rsid="SNP", ea="EA", nea="NEA",
                           eaf="EAF", beta="beta", se="se", p="pval",
                           mlog10p="MLOG10P", build="38")


    sumstats.basic_check()

    # Assign rsIDs using the reference VCF
    sumstats.rsid_to_chrpos2(path=ref_chrpos, n_cores=50)


    # Prepare the final DataFrame for output
    temp_df = sumstats.data.rename(columns={
        'rsID': 'SNP', 'CHR': 'chr', 'POS': 'pos', 'EA': 'EA', 'NEA': 'NEA',
        'EAF': 'EAF', 'BETA': 'beta', 'SE': 'se', 'P': 'pval', 'MLOG10P': 'MLOG10P'
    })


    # Select and order output columns
    output_cols = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'MLOG10P']
    temp_df = temp_df[output_cols]

    # Sort by chromosome and position.
    temp_df = temp_df.sort_values(by=['chr', 'pos'])

    # Save to a gzip-compressed tab-delimited file.
    temp_df.to_csv(output_filepath, sep='\t', index=False, compression='gzip', na_rep='NA')



# ===========================================
# Files requiring assigning rsid & liftover #
# ===========================================
for filename in need_rsid_liftover_files:

    input_file = os.path.join(input_dir, filename)
    ID = filename[:-len("_GWAS_formatted.txt.gz")]
    output_filename = f"{ID}.txt.gz"
    output_filepath = os.path.join(output_dir, output_filename)

    if os.path.exists(output_filepath):
        print(f"Skipping {output_filename}, output already exists: {output_filepath}")
        continue


    sumstats = gl.Sumstats(input_file,
                           snpid="SNP", chrom="chr", pos="pos", ea="EA", nea="NEA",
                           eaf="EAF", beta="beta", se="se", p="pval",
                           mlog10p="MLOG10P", build="19")


    sumstats.basic_check()

    # Assign rsIDs using the reference VCF
    sumstats.assign_rsid(ref_rsid_vcf=ref_rsid_vcf,
                         chr_dict=gl.get_number_to_NC(build="19"), n_cores=50)

    # Liftover
    sumstats.liftover(n_cores=50,
                        from_build="19",
                        to_build="38",
                        remove=True)


    # Prepare the final DataFrame for output
    temp_df = sumstats.data.rename(columns={
        'rsID': 'SNP', 'CHR': 'chr', 'POS': 'pos', 'EA': 'EA', 'NEA': 'NEA',
        'EAF': 'EAF', 'BETA': 'beta', 'SE': 'se', 'P': 'pval', 'MLOG10P': 'MLOG10P'
    })


    # Select and order output columns
    output_cols = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'MLOG10P']
    temp_df = temp_df[output_cols]

    # Remove rows where rsID (SNP column) was not assigned
    temp_df = temp_df.dropna(subset=['SNP'])

    # Save to a gzip-compressed tab-delimited file.
    temp_df.to_csv(output_filepath, sep='\t', index=False, compression='gzip', na_rep='NA')



# =================
# Remaining files #
# =================
# Export without additional processing
for filename in remaining_files:

    input_file = os.path.join(input_dir, filename)
    ID = filename[:-len("_GWAS_formatted.txt.gz")]
    output_filename = f"{ID}.txt.gz"
    output_filepath = os.path.join(output_dir, output_filename)

    if os.path.exists(output_filepath):
        print(f"Skipping {output_filename}, output already exists: {output_filepath}")
        continue


    # Copy the file
    shutil.copy2(input_file, output_filepath)
