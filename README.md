# Genetic liability to type 2 diabetes and prostate cancer risk: analysis code

Code for a multi-ancestry Mendelian randomization (MR) study of genetic liability to type 2 diabetes (T2D) on prostate
cancer (PrCa) risk, its sensitivity analyses, and a two-step MR screen for candidate mediators. The directories follow the
order of the paper. Data are not included.

## Contents

| Directory | Analysis (section of the Results) | Figures | Supplementary Tables |
| --- | --- | --- | --- |
| `00_GWAS_Preprocessing` | Download, formatting and quality control of the GWAS summary statistics | – | – |
| `01_MR` | Ancestry-specific MR and cross-ancestry meta-analysis; MR-Egger, weighted median, MRlap, Steiger filtering; leave-one-ancestry-out | Figure 2 | 3, 4, 6, 7, 8, 10 |
| `02_MVMR_BMI` | Multivariable MR accounting for BMI | Figure 3 | 5 |
| `03_SexHeterogeneity` | MR after excluding instruments with sex-heterogeneous effects | Suppl. Figure 1 | 9 |
| `04_MaleOnlyMR` | MR with male-specific T2D GWASs | Suppl. Figure 2 | – |
| `05_CohortSubtraction` | East Asian MR after subtracting the disease-based cohort (BioBank Japan) | Suppl. Figure 3 | – |
| `06_ReverseMR` | Reverse-direction MR (PrCa → T2D) | Suppl. Figure 4A | – |
| `07_ReverseMR_CohortSubtraction` | Reverse-direction MR after subtracting the disease-based cohort | Suppl. Figure 4B | – |
| `08_TwoStepMR_CardioMetabolic` | Two-step MR: 37 cardiometabolic traits (91 GWASs, four ancestries) | Figure 4, Suppl. Figure 5 | 11 |
| `09_TwoStepMR_SexHormones` | Two-step MR: four sex hormone–related traits | Figure 4, Suppl. Figure 5 | 12 |
| `10_TwoStepMR_Proteins` | Two-step MR and colocalisation: plasma proteins (UKB-PPP) | Figures 4, 5A | 13, 14 |
| `11_TwoStepMR_Metabolites` | Two-step MR and colocalisation: plasma metabolites (CLSA) | Figures 4, 5B | 15, 16 |
| `12_Figures` | All figures | Figures 1–5, Suppl. Figures 1–5 | – |
| `13_SupplementaryTables` | Supplementary Tables 3–16 | – | 3–16 |
| `common` | Proxy search (LDlink) and GRCh38 LD reference, shared by several analyses | – | – |

Supplementary Tables 1 (data sets) and 2 (sample overlap) describe the GWASs and are not produced by code.

## How to run

Every directory has a driver, `00-Pipeline.sh`, which runs its numbered scripts in order. It can be started from anywhere;
all paths inside the scripts are relative to the root of this repository, and results are written next to the scripts.

`00_GWAS_Preprocessing` needs the manual downloads listed at the top of its driver. `01_MR` is required by all other
analyses, and `06_ReverseMR` by `07_ReverseMR_CohortSubtraction`. `12_Figures` and `13_SupplementaryTables` read the
results of 01–11. `10_TwoStepMR_Proteins` and `11_TwoStepMR_Metabolites` record each finished step, so an interrupted run
continues from the first unfinished step when it is started again.

The proxy search uses the LDlink API (<https://ldlink.nih.gov/>). Analyses 01, 02 and 04–09 read the token from
`LDLINK_TOKEN`. Analyses 10 and 11 read `ldlink_tokens.txt`, with one token per line, and start one parallel worker per
token.

```bash
export LDLINK_TOKEN="your-ldlink-token"
printf '%s\n' token1 token2 > ldlink_tokens.txt

bash 00_GWAS_Preprocessing/00-Pipeline.sh
bash 01_MR/00-Pipeline.sh
bash 02_MVMR_BMI/00-Pipeline.sh
bash 03_SexHeterogeneity/00-Pipeline.sh
bash 04_MaleOnlyMR/00-Pipeline.sh
bash 05_CohortSubtraction/00-Pipeline.sh
bash 06_ReverseMR/00-Pipeline.sh
bash 07_ReverseMR_CohortSubtraction/00-Pipeline.sh
bash 08_TwoStepMR_CardioMetabolic/00-Pipeline.sh
bash 09_TwoStepMR_SexHormones/00-Pipeline.sh
bash 10_TwoStepMR_Proteins/00-Pipeline.sh
bash 11_TwoStepMR_Metabolites/00-Pipeline.sh
bash 12_Figures/00-Pipeline.sh
bash 13_SupplementaryTables/00-Pipeline.sh
```

## Outputs

Each analysis writes into its own directory. The MR analyses use this layout (02 and 03 differ slightly; see the table
below):

```text
01_MR/
├── IVs/                  instruments per ancestry (<POP>_T2DIVs.txt)
├── ExposureData/         SNP-exposure associations of the instruments
├── OutcomeData/          SNP-outcome associations (with proxies)
└── Results/
    ├── Data/             harmonised data
    ├── MR/               MR estimates (01: IVW, MR-Egger, weighted median; 03–07: IVW)
    ├── Hetero/           Cochran's Q and I² (01 only)
    ├── Pleio/            MR-Egger intercept (01 only)
    ├── SteigerFiltering/ Steiger-filtered IVW, 9 prevalence combinations (01 only)
    ├── MRlap/            MRlap (01 only)
    ├── MR_Results_Summary.tsv
    └── MR_MetaAnalysis.tsv
```

The two-step MR analyses (08–11) use this layout:

```text
10_TwoStepMR_Proteins/
├── IVs/, ExposureData/   instruments of the mediators
├── Step1MR/, Step2MR/    OutcomeData/ and Results/ (Data/, MR/, Hetero/, Pleio/, SteigerFiltering/)
├── MR_Results_Summary/   Step1MR_Results.tsv, Step2MR_Results.tsv (one row per mediator)
├── TwoStepMR_Results/    selection at each step; TwoStepMR_Summary.tsv
└── Colocalization/       HarmonisedData/, Results/ (10 and 11 only)
```

| Directory | Main results |
| --- | --- |
| `01_MR/Results` | `MR_Results_Summary.tsv`, `MR_MetaAnalysis.tsv`, `MR_LeaveOneAncestryOut*.tsv`, `MRlap/Results/`, `SteigerFiltering/MR/` |
| `02_MVMR_BMI/Results` | `T2D_BMI_Lambda.txt`, `MVMR_IVW_Results.txt` |
| `03_SexHeterogeneity` | `SexHetIVs/<POP>_SexHetIVs.txt`, `Results/MR_Results_Summary.tsv` |
| `04_MaleOnlyMR` | `Results/MR/` (male-specific instruments), `T2DGGI_IVs_MaleEffects/Results/{AllIVs,F10IVs}/MR/` |
| `05_CohortSubtraction/Results`, `07_ReverseMR_CohortSubtraction/Results` | `MR_IVW_Results_Summary_EASMeta_minus_BBJ.tsv`, `MR_IVW_MetaAnalysis_EASMeta_minus_BBJ.tsv` |
| `06_ReverseMR/Results` | `MR_Results_Summary.tsv`, `MR_MetaAnalysis.tsv` |
| `08_TwoStepMR_CardioMetabolic` | `TwoStepMR_Results/<POP>_TwoStepMR_Summary.tsv` |
| `09_TwoStepMR_SexHormones`, `10_TwoStepMR_Proteins`, `11_TwoStepMR_Metabolites` | `TwoStepMR_Results/TwoStepMR_Summary.tsv`; colocalisation (10, 11) in `Colocalization/Results/` |
| `Figures/` | `Figure1–5.png`, `SupplementaryFigure1–5.png` (with PDFs, except Figure 4) |
| `Tables/` | `SupplementaryTables_03-10.xlsx`, `SupplementaryTables_11-16.xlsx` |

`00_GWAS_Preprocessing` writes the formatted GWASs to `Sumstats/<data set>/Processed/`; the analyses only read them. Each
analysis writes its genome-wide significant SNPs to its own `GWS_SNPs/`, and `02_MVMR_BMI` also writes the SNPs shared by the
T2D and BMI GWASs to `02_MVMR_BMI/CommonSNPs/`. Logs of 10 and 11 are in their `logs/` directories.

## Input data

- `Sumstats/<data set>/Processed/`: formatted summary statistics (`SNP chr pos EA NEA EAF beta se pval N MLOG10P`, GRCh38; some
  data sets lack individual columns), produced by `00_GWAS_Preprocessing`. Large data sets can be kept elsewhere
  (`PROTEIN_GWAS_DIR` for UKB-PPP, `CLSA_GWAS_DIR` for CLSA).
  The 11 UK Biobank GWASs of PMID 39789286 (GWAS Catalog GCST90468xxx; EUR APOA, APOB, AST, BFP, BMR, HC, HbA1c, IGF1, TFP,
  Tbil and WC) are used as downloaded: the current files report beta and EAF for `effect_allele`. The copies used for the
  paper (downloaded in May 2025) reported them for `other_allele` and were used with `EA` and `NEA` swapped.
- `ReferenceData/1kg.v3/<POP>`: 1000 Genomes phase 3 PLINK files per ancestry (<http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz>) for
  LD clumping; `ReferenceData/1kg.v3_GRCh38/EUR` for colocalisation (`python common/Create_1kg_GRCh38_PLINK.py --pop EUR`).
- `ReferenceData/1kg.v3_ldsc/<POP>`: LD scores for MRlap (`01_MR/Calculate_LDscores.sh`) and `w_hm3.snplist`.
- `ReferenceData/dbsnp/`: dbSNP build 157 VCFs (GRCh37 and GRCh38) and the rsID → CHR:POS table made from the GRCh38 VCF
  with GWASLab (see `00_GWAS_Preprocessing/00-Pipeline.sh`).
- `ReferenceData/UKBPPP/`: `olink_protein_map_3k_v1.tsv` (Synapse syn51396728) and the rsID maps in `rsid_annotation_files/`
  (Synapse syn51396727).
- `ReferenceData/plink_linux_x86_64_20241022/plink`.

## Software

R 4.3.3, Python 3.9.23, PLINK v1.9.0-b.7.7, METAL (2011-03-25; on the `PATH`, or `METAL=/path/to/metal`), LDSC 1.0.1
(`LDSC_DIR`; conda environment `ldsc`), Ghostscript, aria2.

| R package | Version | R package | Version | Python package | Version |
| --- | --- | --- | --- | --- | --- |
| TwoSampleMR | 0.6.16 | tidyverse | 2.0.0 | pandas | 2.3.3 |
| MRlap | 0.0.3.3 | vroom | 1.6.5 | polars | 1.30.0 |
| MVMR | 0.4.1 | data.table | 1.17.4 | tqdm | 4.67.1 |
| mr.simss | 0.1.0 | openxlsx | 4.2.8 | gwaslab | 3.6.3 |
| MetaSubtract | 1.60 | patchwork | 1.3.0 | mpmath | 1.3.0 |
| coloc | 6.0.0 | ggtext | 0.1.2 | | |
| susieR | 0.14.2 | gridtext | 0.1.6 | | |
| meta | 8.1.0 | ragg | 1.4.0 | | |
| ieugwasr | 1.0.3 | textshaping | 1.0.1 | | |

`mr.simss` is installed from GitHub. Two of its dependencies are no longer on CRAN:

```r
install.packages(c("pracma", "ggrepel", "nortest", "rootSolve"))
remotes::install_github("ropensci/rsnps", upgrade = "never")
remotes::install_github("qingyuanzhao/mr.raps", upgrade = "never")
remotes::install_github("amandaforde/mr.simss", upgrade = "never")
```

The figures use the fonts Noto Sans CJK JP and Liberation Sans. Each driver sets the locale: `LC_ALL=C.UTF-8` for the
analyses and tables, because the SNP order of the harmonised data follows the collation of the locale, and `LC_ALL=C` for the
figures, because the text shaping of the non-ASCII labels depends on it. Where C.UTF-8 is not installed, another UTF-8
locale can be used (en_US.UTF-8 and ja_JP.UTF-8 sort the same way).

The weighted median (main MR only) takes its standard errors from a bootstrap. `01_MR/02-PerformMR.R` fixes the random
seed, so Supplementary Table 6 is reproduced exactly.

## Methods in brief

- **Instruments.** P < 5×10⁻⁸, MAF > 1%, MHC (chr6:28,510,120–33,480,577, GRCh38) excluded, LD clumping (r² < 0.001,
  ±10,000 kb, ancestry-matched 1000 Genomes). Clumping ranks SNPs by 1/(−log₁₀P), because P < ~10⁻²⁰⁰ underflows in R. SNPs missing from
  the outcome GWAS are replaced by a proxy (LDlink, r² > 0.8, MAF > 1%). Proteins: *cis*-pQTLs only (transcription start site ±1 Mb; the gene end for genes on the reverse strand).
- **Estimates.** IVW (multiplicative random effects; Wald ratio with one instrument). The main MR adds MR-Egger, the weighted
  median, MRlap and Steiger filtering. Effects of genetic liability to T2D are per doubling in the odds of T2D (log OR × ln 2).
  Meta-analyses across ancestries use REML random effects.
- **MRlap.** Observed and corrected effects are reported on MRlap's standardised scale (SD/SD).
- **Two-step MR.** A mediator is carried forward if Step 1 is significant (FDR q < 0.05) and passes the sensitivity criteria (I² ≤ 50%, MR-Egger intercept
  P ≥ 0.05, FDR-significant Steiger-filtered IVW), Step 2 likewise, and Step 1 β × Step 2 β < 0. Proteins additionally need colocalisation
  support (PP.H4 ≥ 0.8; coloc.susie when available, otherwise coloc.abf).
