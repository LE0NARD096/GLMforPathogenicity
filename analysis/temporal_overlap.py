"""
Post-release (temporal) set: position overlap with the training data and what explains accuracy.

For each model, every temporal variant is matched to the nearest BRCA1/2 training or validation variant.
Reports, per cohort (former VUS / new submissions):
  - how many variants share their position with a training variant (a different allele: identical
    sequences were already removed by build_temporal_set.py);
  - model accuracy by distance to the nearest training variant, and with same-position variants excluded;
  - accuracy of copying the nearest training label and of the consequence rule, per consequence class.

Usage (from analysis/): python temporal_overlap.py --glm_root ~/GLM
"""
import argparse
import os

import numpy as np
import pandas as pd

from common import load_split

RUNS = [("original random-split", "temporal_repro", "hf_glm_for_BRCA"),
        ("multi-gene", "temporal_multigene", "split_position_multigene")]
BINS, LABELS = [-1, 0, 5, 50, np.inf], ["same position", "1-5 bp", "6-50 bp", ">50 bp"]


def training_variants(glm, split):
    sp = load_split(os.path.join(glm, "data", split), os.path.join(glm, "data", "hf_glm_for_BRCA_annotation.csv"))
    t = pd.concat([sp["train"], sp["dev"]])
    t = t[(t.kind == "variant") & t.vcf.notna() & t.gene.isin(["BRCA1", "BRCA2"])].copy()
    t["pos"] = t.vcf.str.split("-").str[1].astype(int)
    return t.reset_index(drop=True)


def nearest(q, t):
    rows = []
    for gene, p in zip(q.gene, q.pos):
        g = t[t.gene == gene]
        d = (g.pos - p).abs().values
        i = d.argmin()
        rows.append((float(d[i]), g.label.values[i], int((g.pos == p).sum())))
    return pd.DataFrame(rows, columns=["dist", "nn_label", "n_same"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    for name, run, split in RUNS:
        q = pd.read_csv(os.path.join(glm, "results", f"{run}_predictions_annotated.csv"), low_memory=False)
        q = q.reset_index(drop=True)
        q["pos"] = q.vcf.str.split("-").str[1].astype(int)
        t = training_variants(glm, split)
        q = pd.concat([q, nearest(q, t)], axis=1)
        q["ok"] = q.pred == q.label
        q["nn_ok"] = q.nn_label == q.label
        q["rule_ok"] = (q.rule_prob >= 0.5).astype(int) == q.label
        q["bin"] = pd.cut(q.dist.astype(float), BINS, labels=LABELS)
        print(f"\n=== {name} model ({len(t)} BRCA1/2 training + validation variants)")
        for c, g in q.groupby("cohort"):
            x = g[g.n_same == 0]
            print(f"  {c}: n={len(g)}  same position as a training variant: {(g.n_same > 0).sum()}  "
                  f"model {g.ok.mean():.3f}  without same-position {x.ok.mean():.3f} (n={len(x)})  "
                  f"nearest-label copy {g.nn_ok.mean():.3f}  consequence rule {g.rule_ok.mean():.3f}")
            for b, x in g.groupby("bin", observed=True):
                print(f"      {b:14s} n={len(x):3d}  model {x.ok.mean():.2f}  nearest label {x.nn_ok.mean():.2f}")
        print(q.groupby(["cohort", "consequence"]).agg(n=("ok", "size"), pathogenic=("label", "mean"), model=("ok", "mean"),
                                                        nearest_label=("nn_ok", "mean"), rule=("rule_ok", "mean"))
              .round(2).to_string())


if __name__ == "__main__":
    main()
