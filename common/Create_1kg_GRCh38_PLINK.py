#!/usr/bin/env python3
"""Create GRCh38-coordinate PLINK reference files from local 1000G PLINK files.

The genotype data are unchanged. This updates the BIM chromosome and physical
position columns using the local dbSNP GRCh38 rsID->CHR/POS HDF5 index produced
by GWASLab.

Example:
  python common/Create_1kg_GRCh38_PLINK.py --pop EUR
"""

import argparse
import subprocess
from pathlib import Path

import pandas as pd


GROUP_SIZE = 20_000_000


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pop", default="EUR", help="Population prefix in ReferenceData/1kg.v3, e.g. EUR")
    parser.add_argument("--input-dir", default="ReferenceData/1kg.v3")
    parser.add_argument("--output-dir", default="ReferenceData/1kg.v3_GRCh38")
    parser.add_argument(
        "--dbsnp-h5",
        default="ReferenceData/dbsnp/GCF_000001405.40.gz.rsID_CHR_POS_groups_20000000.h5",
        help="GWASLab dbSNP GRCh38 rsID_CHR_POS HDF5 index",
    )
    parser.add_argument("--plink", default="ReferenceData/plink_linux_x86_64_20241022/plink")
    parser.add_argument("--group-size", type=int, default=GROUP_SIZE)
    return parser.parse_args()


def read_bim(bim_path):
    bim = pd.read_csv(
        bim_path,
        sep=r"\s+",
        header=None,
        names=["chr_bim", "SNP", "cm", "pos_bim", "a1", "a2"],
        dtype={"chr_bim": "string", "SNP": "string", "cm": "float64", "pos_bim": "int64", "a1": "string", "a2": "string"},
    )
    rsn = bim["SNP"].str.extract(r"^rs([0-9]+)$", expand=False)
    bim = bim.loc[rsn.notna(), ["chr_bim", "SNP"]].copy()
    bim["rsn"] = rsn.loc[rsn.notna()].astype("int64")
    return bim


def build_update_table(bim, dbsnp_h5, group_size):
    update_chunks = []
    missing_groups = []

    for group_id, bim_group in bim.groupby(bim["rsn"] // group_size, sort=True):
        key = f"/group_{int(group_id)}"
        try:
            dbsnp_group = pd.read_hdf(dbsnp_h5, key=key, columns=["CHR", "POS", "rsn"])
        except (KeyError, FileNotFoundError):
            missing_groups.append(int(group_id))
            continue

        wanted = set(bim_group["rsn"].tolist())
        dbsnp_group = dbsnp_group.loc[dbsnp_group["rsn"].isin(wanted), ["CHR", "POS", "rsn"]]
        if dbsnp_group.empty:
            continue

        merged = bim_group[["SNP", "rsn"]].merge(dbsnp_group, on="rsn", how="inner")
        merged = merged.drop_duplicates(["SNP", "CHR", "POS"])

        n_locations = merged.groupby("SNP")[["CHR", "POS"]].nunique()
        unambiguous_snps = n_locations.index[(n_locations["CHR"] == 1) & (n_locations["POS"] == 1)]
        update_chunks.append(merged.loc[merged["SNP"].isin(unambiguous_snps), ["SNP", "CHR", "POS"]])

    if not update_chunks:
        raise RuntimeError("No variants could be mapped to GRCh38 positions.")

    update = pd.concat(update_chunks, ignore_index=True).drop_duplicates(["SNP"])
    update["CHR"] = update["CHR"].astype("int64")
    update["POS"] = update["POS"].astype("int64")

    if missing_groups:
        print(f"Warning: missing dbSNP HDF5 groups: {sorted(set(missing_groups))}")

    return update


def run_plink(plink, input_prefix, update_file, extract_file, output_prefix):
    cmd = [
        plink,
        "--bfile",
        str(input_prefix),
        "--extract",
        str(extract_file),
        "--update-chr",
        str(update_file),
        "2",
        "1",
        "--update-map",
        str(update_file),
        "3",
        "1",
        "--keep-allele-order",
        "--make-bed",
        "--out",
        str(output_prefix),
    ]
    print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main():
    args = parse_args()
    input_prefix = Path(args.input_dir) / args.pop
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_prefix = output_dir / args.pop

    for suffix in [".bed", ".bim", ".fam"]:
        if not Path(f"{input_prefix}{suffix}").exists():
            raise FileNotFoundError(f"Missing input PLINK file: {input_prefix}{suffix}")

    if not Path(args.dbsnp_h5).exists():
        raise FileNotFoundError(f"Missing dbSNP HDF5 index: {args.dbsnp_h5}")

    bim = read_bim(Path(f"{input_prefix}.bim"))
    update = build_update_table(bim, args.dbsnp_h5, args.group_size)

    update_file = output_dir / f"{args.pop}.GRCh38.update_chr_pos.tsv"
    update.to_csv(update_file, sep="\t", header=False, index=False)
    extract_file = output_dir / f"{args.pop}.GRCh38.mapped_snps.txt"
    update[["SNP"]].to_csv(extract_file, sep="\t", header=False, index=False)

    print(f"Input variants with rsID: {len(bim):,}")
    print(f"Variants mapped to unambiguous GRCh38 positions: {len(update):,}")
    print(f"Update table: {update_file}")
    print(f"Mapped SNP list: {extract_file}")

    run_plink(args.plink, input_prefix, update_file, extract_file, output_prefix)


if __name__ == "__main__":
    main()
