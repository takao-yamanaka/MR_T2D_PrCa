"""
Add the sample size of the protein GWAS to the Step 1 outcome files (column samplesize.outcome, used by Steiger filtering).
The processed UKB-PPP files have no N column, so the same N (GWAS_FIXED_N) is used for every SNP.
"""
import glob
import os

import polars as pl

MR_BASE = os.environ.get("MR_BASE", "10_TwoStepMR_Proteins")
FIXED_N = int(os.environ.get("GWAS_FIXED_N", "54219"))

files = sorted(glob.glob(os.path.join(MR_BASE, "Step1MR", "OutcomeData", "*_Outcome_withProxy_*.txt")))
for path in files:
    od = pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=["NA"])
    if od.height == 0:
        continue
    od.select([c for c in od.columns if c != "samplesize.outcome"]).with_columns(
        pl.lit(FIXED_N).cast(pl.Int64).alias("samplesize.outcome")).write_csv(path + ".tmp", separator="\t", null_value="NA")
    os.replace(path + ".tmp", path)
print(f"{len(files)} Step 1 outcome files")
