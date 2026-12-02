"""
Protein list and cis regions of the UKB-PPP analysis (one row per Olink assay).
Input : ReferenceData/UKBPPP/olink_protein_map_3k_v1.tsv (Synapse syn51396728)
        and the processed protein GWAS (Sumstats/Proteome/UKBPPP_combined/Processed/<ProteinID>.txt.gz)
Output: 10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_ProteinList.tsv (ProteinID = GENE_UNIPROT_OIDxxxxx)
        10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_CisRegions.tsv  (transcription start site +/- 1 Mb, overlapping
        regions of an assay merged; genes on chromosome X are left out)
"""
import os

import pandas as pd

OLINK_MAP = os.environ.get("OLINK_MAP", "ReferenceData/UKBPPP/olink_protein_map_3k_v1.tsv")
OUT = os.environ.get("PROTEIN_REF_DIR", "10_TwoStepMR_Proteins/ReferenceData")
os.makedirs(OUT, exist_ok=True)

om = pd.read_csv(OLINK_MAP, sep="\t", dtype=str)
om["ProteinID"] = om["UKBPPP_ProteinID"].str.replace(r":v1$", "", regex=True).str.replace(":", "_", regex=False)

u = om.drop_duplicates("ProteinID")
pd.DataFrame({
    "ProteinID": u.ProteinID,
    "gene": u.Assay,
    "olink_protein": u.olink_target_fullname,
    "UniProt": u.UniProt,
}).to_csv(os.path.join(OUT, "UKBPPP_combined_ProteinList.tsv"), sep="\t", index=False)

# transcription start site of the encoding gene (GRCh38): gene_start on the forward strand, gene_end on the reverse strand
tss = om["gene_end"].where(om["Strand"] == "-1", om["gene_start"])
regions = []
for pid, c, s in zip(om.ProteinID, om["chr"], tss):
    if c != "X":
        regions.append((pid, c, max(int(s) - 1_000_000, 0), int(s) + 1_000_000))
merged = []
for pid in sorted({r[0] for r in regions}):
    rs = sorted([r for r in regions if r[0] == pid], key=lambda r: (r[1], r[2]))
    cur = None
    for _, c, a, b in rs:
        if cur and cur[0] == c and a <= cur[2]:         # overlapping or book-ended, as bedtools merge
            cur[2] = max(cur[2], b)
        else:
            if cur:
                merged.append((pid, *cur))
            cur = [c, a, b]
    merged.append((pid, *cur))
pd.DataFrame(merged, columns=["ProteinID", "Chromosome", "Cis_Start", "Cis_End"]).to_csv(
    os.path.join(OUT, "UKBPPP_combined_CisRegions.tsv"), sep="\t", index=False)
print(f"{len(u)} assays; {len({m[0] for m in merged})} with a cis region")
