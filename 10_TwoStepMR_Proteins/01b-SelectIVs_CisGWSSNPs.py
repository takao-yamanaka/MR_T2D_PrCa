"""
Extract genome-wide significant cis variants (P < 5e-8 within the cis region: transcription start site +/- 1 Mb) from each protein GWAS.
Columns are kept as text. The files must be sorted by chromosome.
Environment: PROTEIN_GWAS_DIR (GWAS files <ProteinID>.txt.gz), CIS_REGIONS (ProteinID Chromosome Cis_Start Cis_End),
GWS_DIR (output <ProteinID>_GWS_snps.txt). MAF and MHC filters are applied at LD clumping (01c).
"""
import glob, os, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

PROTEIN_GWAS_DIR = os.environ.get("PROTEIN_GWAS_DIR", "Sumstats/Proteome/UKBPPP_combined/Processed")
CIS_REGIONS = os.environ.get("CIS_REGIONS", "10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_CisRegions.tsv")
GWS_DIR = os.environ.get("GWS_DIR", "10_TwoStepMR_Proteins/GWS_SNPs")
THR = 7.301029995663981  # -log10(5e-8)
FIXED_N = os.environ.get("GWAS_FIXED_N", "54219")  # sample size for GWAS files without an N column (UKB-PPP combined: 54219)


def fill_missing_cols(path):
    """GWAS files without MAF / pval / N columns (UKB-PPP combined processed files): add them to the small cis-GWS file
    (MAF from EAF, pval from MLOG10P, N = GWAS_FIXED_N), which LD clumping and MR read."""
    d = pd.read_csv(path, sep="\t", dtype=str)
    changed = False
    if "MAF" not in d and "EAF" in d:
        f = pd.to_numeric(d["EAF"], errors="coerce")
        d["MAF"] = np.minimum(f, 1 - f)
        changed = True
    if "pval" not in d and "MLOG10P" in d:
        d["pval"] = 10 ** -pd.to_numeric(d["MLOG10P"], errors="coerce")
        changed = True
    if "N" not in d:
        if not FIXED_N:
            raise SystemExit(f"{path}: the GWAS has no N column; set GWAS_FIXED_N")
        d["N"] = int(FIXED_N)
        changed = True
    if changed:
        d.to_csv(path, sep="\t", index=False, na_rep="NA")


def one(pid, regs):
    src = os.path.join(PROTEIN_GWAS_DIR, f"{pid}.txt.gz")
    out = os.path.join(GWS_DIR, f"{pid}_GWS_snps.txt")
    spec = ";".join(f"{c},{s},{e}" for c, s, e in regs)
    maxchr = max(c for c, _, _ in regs)
    awk = r"""awk -F'\t' -v spec="%s" -v maxchr=%d -v thr=%r '
      BEGIN { n = split(spec, R, ";"); for (i = 1; i <= n; i++) { split(R[i], x, ","); C[i] = x[1]; S[i] = x[2]; E[i] = x[3] } }
      NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "MLOG10P") ci = i; if ($i == "chr") cc = i; if ($i == "pos") pc = i }; print; next }
      { if ($cc + 0 > maxchr) exit
        for (i = 1; i <= n; i++) if ($cc + 0 == C[i] && $pc + 0 >= S[i] && $pc + 0 <= E[i] && $ci != "NA" && $ci + 0 > thr) { print; break } }'""" % (spec, maxchr, THR)
    subprocess.run(f"zcat '{src}' | {awk} > '{out}.tmp'", shell=True, check=True)
    n = sum(1 for _ in open(out + ".tmp")) - 1
    if n > 0:
        os.replace(out + ".tmp", out)
        fill_missing_cols(out)
    else:
        os.remove(out + ".tmp")
    return pid, n


def main():
    os.makedirs(GWS_DIR, exist_ok=True)
    reg = pd.read_csv(CIS_REGIONS, sep="\t", dtype={"ProteinID": str, "Chromosome": str})
    reg = reg[reg.Chromosome.isin([str(i) for i in range(1, 23)])]
    regs = {p: list(zip(g.Chromosome.astype(int), g.Cis_Start.astype(int), g.Cis_End.astype(int))) for p, g in reg.groupby("ProteinID")}
    files = sorted(glob.glob(os.path.join(PROTEIN_GWAS_DIR, "*.txt.gz")))
    todo = [os.path.basename(f)[:-7] for f in files if os.path.basename(f)[:-7] in regs]
    with ThreadPoolExecutor(12) as ex:
        res = list(ex.map(lambda p: one(p, regs[p]), todo))
    pd.DataFrame(res, columns=["ProteinID", "n_cis_GWS"]).to_csv(os.path.join(os.path.dirname(GWS_DIR.rstrip("/")), "cis_GWS_SNP_counts.tsv"), sep="\t", index=False)
    print(f"{len(files)} GWAS files; {len(todo)} with a cis region; {sum(n > 0 for _, n in res)} with at least one cis-GWS variant")


if __name__ == "__main__":
    main()
