"""
Supplementary table for the reviewers: every BRCA1/2 variant classified in ClinVar after the dataset was frozen
(release 2024-12) with the model predictions, so that each prediction can be checked against the classification
experts reached later.

One row per variant: ClinVar accession, HGVS, cohort (former VUS / new submission), classification in 2024-12 and
now, review status and date of the last evaluation, scores of the random-split model (random split) and of the
multi-gene model, whether each call is correct, a confidence tier, and CADD v1.7, GPN-MSA, REVEL and AlphaMissense
where available. Variants last evaluated after the preprint went online (31 July 2025) are flagged.

Usage (from analysis/): python export_temporal_table.py --glm_root ~/GLM --out ~/GLM/paper/supplementary
"""
import argparse
import os

import pandas as pd

from rebuttal_numbers import load

PREPRINT = pd.Timestamp("2025-07-31")


def tier(p):
    return "confident" if (p > 0.9) | (p < 0.1) else "uncertain (0.1-0.9)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    res, scores = os.path.join(glm, "results"), os.path.join(glm, "data", "scores")
    os.makedirs(args.out, exist_ok=True)

    d = load(res, scores, "temporal_repro", None)
    m = pd.read_csv(os.path.join(res, "temporal_multigene_predictions_annotated.csv"), low_memory=False)[["vcf", "prob", "pred"]]
    d = d.merge(m.rename(columns={"prob": "prob_mg", "pred": "pred_mg"}), on="vcf", how="left")
    assert d.prob_mg.notna().all()
    d["last_evaluated"] = pd.to_datetime(d.last_evaluated_now, format="%b %d, %Y", errors="coerce")

    lab = {0: "benign", 1: "pathogenic"}
    t = pd.DataFrame({
        "ClinVar accession": d.accession,
        "gene": d.gene,
        "HGVS": d.hgvs,
        "GRCh38 (chrom-pos-ref-alt)": d.vcf,
        "variant type": d.variant_type,
        "consequence": d.consequence,
        "cohort": d.cohort.map({"former_VUS": "former VUS", "new": "new submission"}),
        "ClinVar 2024-12": d["clnsig_2024-12"].fillna("not in ClinVar"),
        "ClinVar now (2026-11)": d.clnsig_now,
        "review status now": d.review_now,
        "last evaluated": d.last_evaluated.dt.date,
        "evaluated after preprint (2025-07-31)": d.last_evaluated > PREPRINT,
        "label now": d.label.map(lab),
        "multi-gene model p(pathogenic)": d.prob_mg.round(3),
        "multi-gene model call": d.pred_mg.map(lab),
        "multi-gene model correct": d.pred_mg == d.label,
        "multi-gene model confidence": d.prob_mg.map(tier),
        "random-split model p(pathogenic)": d.prob.round(3),
        "random-split model call": d.pred.map(lab),
        "random-split model correct": d.pred == d.label,
        "CADD v1.7 phred": d.cadd_phred,
        "GPN-MSA (lower = more deleterious)": d.gpn_msa,
        "REVEL": d.revel,
        "AlphaMissense": d.alphamissense,
    }).sort_values(["cohort", "gene", "GRCh38 (chrom-pos-ref-alt)"])
    t.to_csv(os.path.join(args.out, "TableS1_post_release_variants.csv"), index=False)
    try:
        t.to_excel(os.path.join(args.out, "TableS1_post_release_variants.xlsx"), index=False)
    except ImportError:
        print("openpyxl not installed: CSV only")

    print(f"{len(t)} variants written to {args.out}")
    for name, sel in [("all", slice(None)), ("evaluated after the preprint", t["evaluated after preprint (2025-07-31)"])]:
        g = t[sel]
        print(f"\n== {name}: n={len(g)}")
        for c, x in g.groupby("cohort"):
            conf = x["multi-gene model confidence"] == "confident"
            print(f"  {c:15s} n={len(x):3d} pathogenic={int((x['label now'] == 'pathogenic').sum()):3d}  "
                  f"multi-gene acc {x['multi-gene model correct'].mean():.3f} (confident: {conf.mean():.0%} of variants, "
                  f"acc {x.loc[conf, 'multi-gene model correct'].mean():.3f})  "
                  f"random-split acc {x['random-split model correct'].mean():.3f}")


if __name__ == "__main__":
    main()
