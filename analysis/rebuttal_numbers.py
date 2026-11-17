"""
Numbers quoted in the rebuttal letter that are not printed by evaluate.py:
  A. model vs CADD / GPN-MSA / REVEL / AlphaMissense / consequence rule on the same variants
     (leakage-controlled test sets, temporal set, BRCA1 SGE)
  B. expert-panel (ENIGMA, ClinVar 3-star) subset
  C. benign variants vs wild-type windows (shortcut check)
  D. calibration (expected calibration error, reliability bins) and confusion matrices

Usage (from analysis/): python rebuttal_numbers.py --glm_root ~/GLM > ../../results/rebuttal_numbers.txt
"""
import argparse
import os

import numpy as np
import pandas as pd
from sklearn.metrics import confusion_matrix, roc_auc_score

from figures import boot_auc

TOOLS = [("model", "prob", 0.5), ("CADD v1.7", "cadd_phred", 20), ("GPN-MSA", "neg_gpn_msa", None),
         ("REVEL", "revel", 0.5), ("AlphaMissense", "alphamissense", 0.564), ("consequence rule", "rule_prob", 0.5)]


def load(res, scores, name, extra_mv):
    d = pd.read_csv(os.path.join(res, f"{name}_predictions_annotated.csv"), low_memory=False)
    d = d[d.label >= 0].copy()
    x = pd.read_csv(os.path.join(scores, "snv_scores_extra.tsv"), sep="\t")
    d = d.drop(columns=["cadd_phred"], errors="ignore").merge(x, on="vcf", how="left")
    d["neg_gpn_msa"] = -d.gpn_msa
    if extra_mv is not None:
        d = d.merge(extra_mv, on="vcf", how="left", suffixes=("", "_mv"))
        for c in ["revel", "alphamissense"]:
            d[c] = d[c].fillna(d[c + "_mv"])
    return d


def tool_table(d, title, tools=TOOLS):
    print(f"\n### {title}")
    for sub, sel in [("SNVs with CADD + GPN-MSA", d.cadd_phred.notna() & d.gpn_msa.notna()),
                     ("missense with all tools", (d.consequence == "missense") & d.cadd_phred.notna()
                      & d.gpn_msa.notna() & d.revel.notna() & d.alphamissense.notna())]:
        g = d[sel]
        if g.label.nunique() < 2:
            continue
        print(f"  {sub}: n={len(g)} ({int(g.label.sum())} pathogenic)")
        for name, col, thr in tools:
            if col not in g or g[col].isna().any() or (sub.startswith("SNVs") and name in ("REVEL", "AlphaMissense")):
                continue
            lo, hi = boot_auc(g.label, g[col])
            acc = f"acc {((g[col] >= thr).astype(int) == g.label).mean():.3f}" if thr is not None else "acc   -  "
            print(f"    {name:17s} AUC {roc_auc_score(g.label, g[col]):.3f} [{lo:.3f}-{hi:.3f}]  {acc}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    res, scores = os.path.join(glm, "results"), os.path.join(glm, "data", "scores")
    mv = pd.read_csv(os.path.join(scores, "myvariant_revel_alphamissense_multigene.csv"))[["vcf", "revel", "alphamissense"]]

    runs = {"random split (paper)": "repro_test", "position split, BRCA-only": "split_position",
            "position split, multi-gene": "split_position_multigene"}
    data = {k: load(res, scores, v, mv if "multi" in v else None) for k, v in runs.items()}
    m = data["position split, multi-gene"]

    print("=== A. tools on the same variants")
    for k, d in data.items():
        tool_table(d[d.gene.isin(["BRCA1", "BRCA2"])], f"{k}, BRCA1/2 test")
    tool_table(m[~m.gene.isin(["BRCA1", "BRCA2"])], "position split, multi-gene, 12 new genes test")
    for name in ["temporal_repro", "temporal_multigene", "sge_repro", "sge_multigene"]:
        d = load(res, scores, name, None)
        if name == "sge_multigene":  # same rule as sge_repro (unseen file): drop SNVs in train/dev of this model
            seen = pd.concat([pd.read_csv(os.path.join(glm, "data", "split_position_multigene", f"{s}_annotation.csv"),
                                          usecols=["vcf"]) for s in ["train", "dev"]]).vcf
            d = d[~d.vcf.isin(seen)]
        tool_table(d, name)

    print("\n=== B. expert panel (ClinVar 3-star = ENIGMA for BRCA1/2) vs 2-star, BRCA1/2 test variants")
    for k, d in data.items():
        v = d[(d.kind == "variant") & d.gene.isin(["BRCA1", "BRCA2"])]
        out = {s: f"{(g.pred == g.label).mean():.3f} (n={len(g)})" for s, g in v.groupby("stars_2024-12")}
        print(f"  {k:28s}", out)

    print("\n=== C. benign variants vs wild-type windows (specificity), BRCA1/2 test")
    for k, d in data.items():
        d = d[d.gene.isin(["BRCA1", "BRCA2"])]
        b, w = d[(d.kind == "variant") & (d.label == 0)], d[d.kind == "WT"]
        p = d[(d.kind == "variant") & (d.label == 1)]
        print(f"  {k:28s} benign variants {(b.pred == 0).mean():.3f} (n={len(b)})  WT windows {(w.pred == 0).mean():.3f} "
              f"(n={len(w)})  pathogenic {(p.pred == 1).mean():.3f} (n={len(p)})  "
              f"AUC benign-variant vs pathogenic {roc_auc_score(np.r_[np.zeros(len(b)), np.ones(len(p))], np.r_[b.prob, p.prob]):.3f}")

    print("\n=== D. calibration and confusion matrices")
    for k, d in list(data.items()) + [("temporal, multi-gene", load(res, scores, "temporal_multigene", None))]:
        bins = pd.cut(d.prob, np.linspace(0, 1, 11), include_lowest=True)
        g = d.groupby(bins, observed=True).agg(n=("label", "size"), mean_p=("prob", "mean"), frac_path=("label", "mean"))
        ece = (g.n * (g.mean_p - g.frac_path).abs()).sum() / g.n.sum()
        tn, fp, fn, tp = confusion_matrix(d.label, d.pred, labels=[0, 1]).ravel()
        print(f"  {k:28s} ECE {ece:.3f}  confusion TN {tn} FP {fp} FN {fn} TP {tp}  "
              f"sens {tp / (tp + fn):.3f} spec {tn / (tn + fp):.3f}")
        print("    reliability:", "; ".join(f"{r.mean_p:.2f}->{r.frac_path:.2f} (n={r.n})" for r in g.itertuples()))


if __name__ == "__main__":
    main()
