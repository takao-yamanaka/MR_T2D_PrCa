"""
Genome-wide significant variants (P < 5e-8) of each CLSA metabolite GWAS (step 1 of the IV selection).
The 1,091 CLSA metabolites are used; the 309 metabolite ratios are not.
Also writes the metabolite list of the analysis (ReferenceData/CLSA_MetaboliteList.tsv), which the later steps use
for Metabolon IDs and names. Rows are copied as text, so nothing is reformatted.
Inputs : ${CLSA_GWAS_DIR}/<GCST>.txt.gz (SNP chr pos EA NEA EAF beta se pval MLOG10P), ${METABOLITE_LIST}
Outputs: ${MR_BASE}/GWS_SNPs/<GCST>_GWS_snps.txt, ${MR_BASE}/GWS_SNPs/GWS_SNP_counts.tsv
"""
import os

os.environ.setdefault("POLARS_MAX_THREADS", "2")

import math
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

import polars as pl

MR_BASE = os.environ.get("MR_BASE", "11_TwoStepMR_Metabolites")
CLSA_GWAS_DIR = os.environ.get("CLSA_GWAS_DIR", "Sumstats/Metabolome/CLSA/Processed")
METABOLITE_LIST = os.environ.get("METABOLITE_LIST", "11_TwoStepMR_Metabolites/CLSA_Metabolites.tsv")
GWS_DIR = os.path.join(MR_BASE, "GWS_SNPs")
REF_DIR = os.path.join(MR_BASE, "ReferenceData")
WORKERS = int(os.environ.get("GWS_WORKERS", "8"))
MLOG10P_THRESHOLD = -math.log10(5e-8)


def extract(gcst):
    path = os.path.join(CLSA_GWAS_DIR, f"{gcst}.txt.gz")
    df = pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=["NA"])
    # P < 5e-8 on the pval text (6 significant digits; floors at 4.94e-324); MLOG10P only if pval is missing
    p = pl.col("pval").cast(pl.Float64, strict=False)
    gws = df.filter(pl.when(p.is_not_null()).then(p < 5e-8).otherwise(pl.col("MLOG10P").cast(pl.Float64) > MLOG10P_THRESHOLD))
    out = os.path.join(GWS_DIR, f"{gcst}_GWS_snps.txt")
    if gws.height:
        gws.write_csv(out + ".tmp", separator="\t", null_value="NA")
        os.replace(out + ".tmp", out)
    elif os.path.exists(out):
        os.remove(out)
    return gcst, df.height, gws.height


def main():
    os.makedirs(GWS_DIR, exist_ok=True)
    os.makedirs(REF_DIR, exist_ok=True)
    ml = pl.read_csv(METABOLITE_LIST, separator="\t", infer_schema_length=0, null_values=["NA"])
    met = (ml.filter(pl.col("CLSA_GCST").is_not_null())
             .select("CLSA_GCST", "Metabolon_ID", pl.col("Metabolites_CLSA").alias("Metabolite"), "N_CLSA")
             .sort("CLSA_GCST"))
    if met.height != 1091 or met["CLSA_GCST"].n_unique() != met.height:
        raise SystemExit(f"expected 1,091 unique CLSA metabolites in {METABOLITE_LIST}, found {met.height}")
    missing = [g for g in met["CLSA_GCST"] if not os.path.exists(os.path.join(CLSA_GWAS_DIR, f"{g}.txt.gz"))]
    if missing:
        raise SystemExit(f"{len(missing)} CLSA GWAS files missing in {CLSA_GWAS_DIR}, e.g. {missing[:5]}")
    met.write_csv(os.path.join(REF_DIR, "CLSA_MetaboliteList.tsv"), separator="\t", null_value="NA")

    counts = []
    with ProcessPoolExecutor(max_workers=WORKERS, mp_context=mp.get_context("spawn")) as ex:
        for fut in as_completed([ex.submit(extract, g) for g in met["CLSA_GCST"]]):
            counts.append(fut.result())
    pl.DataFrame(counts, schema=["CLSA_GCST", "n_variants", "n_GWS"], orient="row").sort("CLSA_GCST").write_csv(
        os.path.join(GWS_DIR, "GWS_SNP_counts.tsv"), separator="\t")
    print(f"{len(counts)} CLSA metabolite GWAS; {sum(n > 0 for *_, n in counts)} with at least one variant at P < 5e-8")


if __name__ == "__main__":
    main()
