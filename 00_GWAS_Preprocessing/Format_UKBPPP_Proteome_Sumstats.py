import os
import tarfile
import gzip
import pandas as pd
from io import BytesIO
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm

# Input directory containing .tar files
UKBPPP_PROTEOME_DIR = "Sumstats/Proteome/UKBPPP_combined/Original/"  # Downloaded GWAS data
# Output directory to save processed .txt.gz files
OUTPUT_DIR = "Sumstats/Proteome/UKBPPP_combined/Processed/"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Directory containing chr-specific rsID mapping files
rsid_MAP_DIR = "ReferenceData/UKBPPP/rsid_annotation_files/"

# Set of valid nucleotide alleles
VALID_BASES = {"A", "T", "C", "G"}

def process_tar_file(tar_path, unique_id_from_filename):
    """
    Processes a single .tar file.
    Extracts data from gzipped CSVs, merges with rsID maps, filters, and saves.
    """
    all_data = []
    try:
        with tarfile.open(tar_path, "r") as tar:
            for member in tar.getmembers():
                # Skip chrX and non-gzipped files
                if "chrX" in member.name or not member.name.endswith(".gz"):
                    continue
                f_extracted = tar.extractfile(member)
                if f_extracted is None:
                    continue
                with gzip.open(BytesIO(f_extracted.read()), 'rt') as gzfile:
                    try:
                        # Read and extract required columns
                        df = pd.read_csv(gzfile, sep=' ', dtype=str)
                        df = df[["CHROM", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "LOG10P", "ID"]].copy()
                        df = df.rename(columns={
                            "CHROM": "chr",
                            "GENPOS": "pos",
                            "ALLELE1": "EA",
                            "ALLELE0": "NEA",
                            "A1FREQ": "EAF",
                            "BETA": "beta",
                            "SE": "se",
                            "LOG10P": "MLOG10P"
                        })

                        # Keep only rows with valid single-letter alleles (A/T/C/G)
                        df = df[df["EA"].isin(VALID_BASES) & df["NEA"].isin(VALID_BASES)]

                        if df.empty:
                            print(f"Skipping {member.name} in {os.path.basename(tar_path)} as it became empty after allele filtering.")
                            continue

                        # Load rsID mapping for current chromosome
                        # Ensure 'chr' column has consistent values before accessing iloc[0]
                        if df["chr"].nunique() > 1:
                            print(f"Warning: Multiple chromosomes found in {member.name} from {os.path.basename(tar_path)}. Using first: {df['chr'].iloc[0]}")
                        chr_num = df["chr"].iloc[0]
                        rsid_file_path = os.path.join(rsid_MAP_DIR, f"olink_rsid_map_mac5_info03_b0_7_chr{chr_num}_patched_v2.tsv.gz")
                        if not os.path.exists(rsid_file_path):
                            print(f"rsID mapping file not found: {rsid_file_path} for {member.name}. Skipping this member.")
                            continue
                        rsid_df = pd.read_csv(rsid_file_path, sep='\t', dtype=str)

                        # Merge on shared ID column
                        df = df.merge(rsid_df[["ID", "rsid"]], on="ID", how="inner")

                        # Keep only rows where rsid starts with "rs"
                        df = df[df["rsid"].str.startswith("rs")]

                        # Reorder columns
                        df = df.rename(columns={"rsid": "SNP"})
                        df = df[["SNP", "chr", "pos", "EA", "NEA", "EAF", "beta", "se", "MLOG10P"]]
                        all_data.append(df)

                    except Exception as e:
                        print(f"Failed to process member {member.name} in {os.path.basename(tar_path)}: {e}")

        # Combine and filter the merged dataframe
        if all_data:
            merged = pd.concat(all_data, ignore_index=True)

            # Convert to int only if not empty and column exists
            if not merged.empty and "chr" in merged.columns:
                merged["chr"] = pd.to_numeric(merged["chr"], errors='coerce').dropna().astype(int)
            if not merged.empty and "pos" in merged.columns:
                merged["pos"] = pd.to_numeric(merged["pos"], errors='coerce').dropna().astype(int)

            if merged.empty or "chr" not in merged.columns or "pos" not in merged.columns:
                print(f"Skipping save for {os.path.basename(tar_path)} as merged data is empty or missing chr/pos after processing.")
                return None

            merged = merged.sort_values(by=["chr", "pos"])

            # Normalize allele pair (unordered) and SNP position for filtering
            merged["allele_pair"] = merged.apply(
                lambda row: ":".join(sorted([str(row["EA"]), str(row["NEA"])])),
                axis=1
            )
            merged["chr_pos"] = merged["chr"].astype(str) + ":" + merged["pos"].astype(str)

            # Remove multi-allelic SNPs
            allele_counts = merged.groupby("chr_pos")["allele_pair"].nunique()
            multi_allelic = allele_counts[allele_counts > 1].index
            merged = merged[~merged["chr_pos"].isin(multi_allelic)]

            # Remove duplicates, keeping only the first occurrence
            merged = merged.drop_duplicates(subset=["chr_pos", "allele_pair"], keep="first")

            # Drop helper columns
            filtered_df = merged.drop(columns=["allele_pair", "chr_pos"])

            # Output file path with unique ID
            output_path = os.path.join(OUTPUT_DIR, f"{unique_id_from_filename}.txt.gz")
            filtered_df.to_csv(output_path, sep='\t', index=False, compression='gzip')
            print(f"Saved: {output_path}")
            return output_path
        else:
            print(f"No data processed for {os.path.basename(tar_path)}.")
            return None

    except Exception as e:
        print(f"Failed to process tar file {os.path.basename(tar_path)}: {e}")
        return None


def main():
    tar_files_to_process = []
    for fname in os.listdir(UKBPPP_PROTEOME_DIR):
        if fname.endswith(".tar"):
            tar_path = os.path.join(UKBPPP_PROTEOME_DIR, fname)
            unique_id = fname.split("_v1")[0] # Extract unique protein ID from tar filename
            tar_files_to_process.append((tar_path, unique_id))

    if not tar_files_to_process:
        print("No .tar files found to process.")
        return

    processed_files_count = 0
    with ProcessPoolExecutor(max_workers=30) as executor:
        future_to_tar = {executor.submit(process_tar_file, tar_path, unique_id): tar_path for tar_path, unique_id in tar_files_to_process}
        for future in tqdm(as_completed(future_to_tar), total=len(tar_files_to_process), desc="Processing TAR files"):
            tar_path_completed = future_to_tar[future]
            try:
                result_path = future.result()
                if result_path:
                    processed_files_count +=1
            except Exception as exc:
                print(f"Tar file {os.path.basename(tar_path_completed)} generated an exception: {exc}")

    print(f"\n--- Processing Summary ---")
    print(f"Total .tar files found: {len(tar_files_to_process)}")
    print(f"Total .txt.gz files successfully processed and saved: {processed_files_count}")

if __name__ == "__main__":
    main()
