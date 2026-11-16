"""
Multi-gene vs BRCA-only model on the identical BRCA position-grouped test set, and accuracy as a function
of the distance to the nearest labelled training variant (replaces the region-blocked split as a measure of
dependence on annotated neighbours).

Usage (from GLM/results):
  python ../GLMforPathogenicity/analysis/compare_multigene.py --glm_root ~/GLM
"""
import argparse
import os

import numpy as np
import pandas as pd
from statsmodels.stats.contingency_tables import mcnemar

from common import report

BINS = [0, 50, 250, 1000, np.inf]
BIN_LABELS = ["1-50 bp", "51-250 bp", "251-1000 bp", ">1000 bp"]


def nearest_train(test, train):
    """Distance to, and label of, the nearest training variant of the same gene (variants only)."""
    dist, lab = np.full(len(test), np.inf), np.full(len(test), np.nan)
    tv = train[train.kind == "variant"]
    for gene, g in tv.groupby("gene"):
        pos = g.variant_pos.values.astype(float)
        o = np.argsort(pos)
        pos, labels = pos[o], g.label.values[o]
        idx = np.where((test.gene == gene).values & test.variant_pos.notna().values)[0]
        q = test.variant_pos.values[idx].astype(float)
        j = np.searchsorted(pos, q)
        lo, hi = np.clip(j - 1, 0, len(pos) - 1), np.clip(j, 0, len(pos) - 1)
        dlo, dhi = np.abs(q - pos[lo]), np.abs(pos[hi] - q)
        best = np.where(dlo <= dhi, lo, hi)
        dist[idx], lab[idx] = np.minimum(dlo, dhi), labels[best]
    return dist, lab


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    res = os.path.join(glm, "results")
    brca_only = pd.read_csv(os.path.join(res, "split_position_predictions_annotated.csv"), low_memory=False)
    multi = pd.read_csv(os.path.join(res, "split_position_multigene_predictions_annotated.csv"), low_memory=False)
    train = pd.read_csv(os.path.join(glm, "data", "split_position_multigene", "train_annotation.csv"), low_memory=False)

    mb = multi[multi.gene.isin(["BRCA1", "BRCA2"])].reset_index(drop=True)
    assert (mb.sequence.values == brca_only.sequence.values).all(), "BRCA test sets differ"

    print("=== BRCA1/2 position-grouped test set (identical sequences): BRCA-only vs multi-gene model")
    rows = []
    for name, sel in [("all", np.ones(len(mb), bool)), ("variants only", (mb.kind == "variant").values)]:
        for m, d in [("BRCA-only", brca_only), ("multi-gene", mb)]:
            report(f"{name:14s} {m}", d.label[sel], d.pred[sel], d.prob[sel])
        a, b = (brca_only.pred == brca_only.label).values[sel], (mb.pred == mb.label).values[sel]
        t = mcnemar([[np.sum(a & b), np.sum(a & ~b)], [np.sum(~a & b), np.sum(~a & ~b)]], exact=True)
        print(f"{'':14s} McNemar: only BRCA-only correct {np.sum(a & ~b)}, only multi-gene correct {np.sum(~a & b)}, p={t.pvalue:.2g}\n")

    for c, g in mb.groupby("consequence"):
        if len(g) < 10:
            continue
        o = brca_only.loc[g.index]
        rows.append({"consequence": c, "n": len(g), "pathogenic %": round(100 * g.label.mean(), 1),
                     "BRCA-only acc": round((o.pred == o.label).mean(), 3),
                     "multi-gene acc": round((g.pred == g.label).mean(), 3)})
    t = pd.DataFrame(rows)
    t["delta"] = (t["multi-gene acc"] - t["BRCA-only acc"]).round(3)
    print(t.to_string(index=False))
    t.to_csv(os.path.join(res, "multigene_vs_brcaonly_by_consequence.csv"), index=False)

    print("\n=== Accuracy by distance to the nearest labelled training variant (variants only)")
    multi["dist"], multi["nn_label"] = nearest_train(multi, train)
    brca_only["dist"], brca_only["nn_label"] = multi.loc[multi.gene.isin(["BRCA1", "BRCA2"]), ["dist", "nn_label"]].values.T
    out = []
    for subset, d in [("multi-gene model, new genes", multi[~multi.gene.isin(["BRCA1", "BRCA2"])]),
                      ("multi-gene model, BRCA1/2", multi[multi.gene.isin(["BRCA1", "BRCA2"])]),
                      ("BRCA-only model, BRCA1/2", brca_only)]:
        d = d[d.kind == "variant"].copy()
        d["bin"] = pd.cut(d.dist, BINS, labels=BIN_LABELS)
        for b, g in d.groupby("bin", observed=True):
            out.append({"subset": subset, "distance": b, "n": len(g), "pathogenic %": round(100 * g.label.mean(), 1),
                        "model acc": round((g.pred == g.label).mean(), 3),
                        "nearest-label acc": round((g.nn_label == g.label).mean(), 3)})
    t = pd.DataFrame(out)
    print(t.to_string(index=False))
    t.to_csv(os.path.join(res, "multigene_by_distance.csv"), index=False)

    print("\n=== Nearest-training-variant label copy vs model, all test variants")
    v = multi[multi.kind == "variant"]
    for name, d in [("new genes", v[~v.gene.isin(["BRCA1", "BRCA2"])]), ("BRCA1/2", v[v.gene.isin(["BRCA1", "BRCA2"])])]:
        report(f"{name:10s} model", d.label, d.pred, d.prob, ci=False)
        report(f"{name:10s} nearest label", d.label, d.nn_label.astype(int), ci=False)


if __name__ == "__main__":
    main()
