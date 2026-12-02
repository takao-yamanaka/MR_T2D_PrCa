"""
Number of candidate mediators left after each step of the two-step MR (T2D -> mediator -> PrCa), for Figure 4.

The selection re-applies the rules of the TwoStepMR scripts (08-11) to their MR summary tables and is checked against the
tables written by those scripts:
  Step 1             : BH-FDR over all candidates, q < 0.05
  Step 1 sensitivity : I2 <= 0.5, MR-Egger intercept P >= 0.05 and Steiger-filtered IVW BH-FDR q < 0.05, among the
                       FDR-significant candidates. I2 or Egger that cannot be computed (too few IVs) counts as a pass.
  Step 2             : BH-FDR among the Step 1 passes with a Step 2 estimate, q < 0.05
  Step 2 sensitivity : as in Step 1
  Direction          : Step 1 beta x Step 2 beta < 0
  Colocalisation     : proteins, PP.H4 >= 0.8 (coloc.susie when available, otherwise coloc.abf)
Output: Figures/Figure4_Counts.tsv
"""
import os

import numpy as np
import polars as pl

CARDIO, SEX = "08_TwoStepMR_CardioMetabolic", "09_TwoStepMR_SexHormones"
PROT, MET = "10_TwoStepMR_Proteins", "11_TwoStepMR_Metabolites"
COLOC_THRESHOLD = 0.8


def read(path):
    return pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=["NA"])


def bh(p):
    """Benjamini-Hochberg q-values; NA stays NA and is not counted, as in R p.adjust."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    n = int(ok.sum())
    if n == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)[::-1]
    ranks = np.arange(n, 0, -1)
    qq = np.minimum(np.minimum.accumulate(pv[order] * n / ranks), 1.0)
    out = np.empty(n)
    out[order] = qq
    q[ok] = out
    return q


def summary_table(path, step, id_col, population=None):
    """Main estimate (IVW, or Wald ratio with one IV) and sensitivity statistics from one MR summary table."""
    d = read(path)
    if population is not None:
        d = d.filter(pl.col("population") == population)
    f = lambda c: pl.col(c).cast(pl.Float64)
    s = str(step)
    beta = (pl.coalesce(f("IVW_beta_per_doubling"), f("Wald_ratio_beta_per_doubling")) if step == 1
            else pl.coalesce(f("IVW_beta"), f("Wald_ratio_beta")))
    return d.select(
        pl.col(id_col).alias("id"), beta.alias(f"b{s}"), pl.coalesce(f("IVW_pval"), f("Wald_ratio_pval")).alias(f"p{s}"),
        f("Steiger_pval").alias(f"sp{s}"), f("isquared").alias(f"i2_{s}"), f("Egger_intercept_pval").alias(f"eg{s}"),
        pl.col("n_IVs").cast(pl.Int64).alias(f"n{s}"),
    ).filter(pl.col(f"b{s}").is_not_null())


def passes(df, s):
    num = lambda c: df[c].cast(pl.Float64)  # empty tables otherwise have a null dtype
    return (~(num(f"i2_{s}").fill_null(0) > 0.5)) & (~(num(f"eg{s}").fill_null(1) < 0.05)) & (num(f"sq{s}").fill_null(1) < 0.05)


def select(d):
    d = d.with_columns(pl.Series("q1", bh(d["p1"])))
    f1 = d.filter(pl.col("q1") < 0.05)
    f1 = f1.with_columns(pl.Series("sq1", bh(f1["sp1"])))
    p1 = f1.filter(passes(f1, "1"))
    t2 = p1.filter(pl.col("b2").is_not_null())
    t2 = t2.with_columns(pl.Series("q2", bh(t2["p2"])))
    f2 = t2.filter(pl.col("q2") < 0.05)
    f2 = f2.with_columns(pl.Series("sq2", bh(f2["sp2"])))
    p2 = f2.filter(passes(f2, "2"))
    neg = p2.filter(pl.col("b1") * pl.col("b2") < 0)
    return {"n": d.height, "step1_fdr": f1.height, "step1_pass": p1.height, "step2_tested": t2.height,
            "step2_fdr": f2.height, "step2_pass": p2.height, "negative_mediation": neg.height}, neg


def official_counts(step1, step1_sens, step2, negative, population=None):
    """Counts written by the TwoStepMR scripts themselves."""
    tabs = [read(p) for p in (step1, step1_sens, step2, negative)]
    if population is not None:
        tabs = [t.filter(pl.col("population") == population) if "population" in t.columns else t for t in tabs]
    s1, sens, s2, neg = tabs
    sig1 = [c for c in s1.columns if c.startswith("Step1MR") and c.endswith("Significance")][0]
    sig2 = [c for c in s2.columns if c.startswith("Step2MR") and c.endswith("Significance")][0]
    return {"n": s1.height, "step1_fdr": int((s1[sig1] == "FDR").sum()),
            "step1_pass": int((sens["Step1MR_sensitivity_test"] == "Pass").sum()),
            "step2_tested": s2.height, "step2_fdr": int((s2[sig2] == "FDR").sum()), "negative_mediation": neg.height}


def main():
    rows = []

    def add(cls, pop, data, official):
        counts, neg = select(data)
        bad = {k: (counts[k], v) for k, v in official.items() if counts[k] != v}
        if bad:
            raise SystemExit(f"{cls} {pop}: counts differ from the TwoStepMR outputs: {bad}")
        counts["coloc_pass"] = None
        rows.append({"class": cls, "population": pop, **counts})
        return neg

    mr, tw = f"{CARDIO}/MR_Results_Summary", f"{CARDIO}/TwoStepMR_Results"
    for pop in ["EUR", "EAS", "AFR", "AMR"]:
        add("cardiometabolic", pop,
            summary_table(f"{mr}/Step1MR_Results.tsv", 1, "trait", pop).join(summary_table(f"{mr}/Step2MR_Results.tsv", 2, "trait", pop), on="id", how="left"),
            official_counts(f"{tw}/{pop}_Step1MR_Results.tsv", f"{tw}/{pop}_Step1MR_FDR_SensitivityTests.tsv",
                            f"{tw}/{pop}_Step2MR_Results.tsv", f"{tw}/{pop}_TwoStepMR_NegativeMediationEffect_Mediators.tsv"))
    mr, tw = f"{SEX}/MR_Results_Summary", f"{SEX}/TwoStepMR_Results"
    add("sex_hormones", "EUR",
        summary_table(f"{mr}/Step1MR_Results.tsv", 1, "trait").join(summary_table(f"{mr}/Step2MR_Results.tsv", 2, "trait"), on="id", how="left"),
        official_counts(f"{tw}/Step1MR_Results.tsv", f"{tw}/Step1MR_FDR_SensitivityTests.tsv",
                        f"{tw}/Step2MR_Results.tsv", f"{tw}/TwoStepMR_NegativeMediationEffect_Mediators.tsv"))
    mr, tw = f"{PROT}/MR_Results_Summary", f"{PROT}/TwoStepMR_Results"
    neg = add("proteins", "combined",
              summary_table(f"{mr}/Step1MR_Results.tsv", 1, "ID").join(summary_table(f"{mr}/Step2MR_Results.tsv", 2, "ID"), on="id", how="left"),
              official_counts(f"{tw}/Step1MR_Results.tsv", f"{tw}/Step1MR_SensitivityTests.tsv",
                              f"{tw}/Step2MR_Results.tsv", f"{tw}/TwoStepMR_NegativeMediationEffect_Proteins.tsv"))
    coloc = {r["ProteinID"]: float(r["PP.H4"]) for r in
             read(f"{PROT}/Colocalization/Results/ColocalizationAnalysis_SelectedMethod_Summary_All_Proteins.txt").to_dicts()
             if r["PP.H4"] is not None}
    rows[-1]["coloc_pass"] = sum(coloc.get(i, 0.0) >= COLOC_THRESHOLD for i in neg["id"])
    mr, tw = f"{MET}/MR_Results_Summary", f"{MET}/TwoStepMR_Results"
    ids = read(f"{MET}/ReferenceData/CLSA_MetaboliteList.tsv")["CLSA_GCST"]
    add("metabolites", "EUR",
        summary_table(f"{mr}/Step1MR_Results.tsv", 1, "ID").filter(pl.col("id").is_in(ids.implode())).join(
            summary_table(f"{mr}/Step2MR_Results.tsv", 2, "ID"), on="id", how="left"),
        official_counts(f"{tw}/Step1MR_Results.tsv", f"{tw}/Step1MR_SensitivityTests.tsv",
                        f"{tw}/Step2MR_Results.tsv", f"{tw}/TwoStepMR_NegativeMediationEffect_Metabolites.tsv"))

    os.makedirs("Figures", exist_ok=True)
    out = pl.DataFrame(rows, infer_schema_length=None)
    out.write_csv("Figures/Figure4_Counts.tsv", separator="\t", null_value="NA")
    with pl.Config(tbl_cols=20, tbl_width_chars=200):
        print(out)


if __name__ == "__main__":
    main()
