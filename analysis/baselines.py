"""
Step 2 of the revision (Reviewer 2 methodological #4, Reviewer 3): simple baselines trained and
tested on exactly the same split as DNABERT-2.

  consequence_rule : majority label per molecular consequence (from ClinVar HGVS), learned on train.
                     Uses transcript annotation -> knowledge DNABERT-2 does not get.
  kmer_logreg      : bag of k-mers (k=3..6) of the raw 500bp sequence + logistic regression.
                     Sequence-only, same input as DNABERT-2, no language model.
  annot_gbm        : gradient boosting on annotation features (consequence, variant type,
                     length change, frameshift, gene, genomic position).

Usage: python analysis/baselines.py --data_dir <split dir> --annotation <annotation csv> [--out preds.csv]
"""
import argparse

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import MaxAbsScaler

from common import load_split, report, subsets


def annot_features(df):
    spdi = df.spdi.fillna("::: :").str.split(":")
    dl = spdi.str[2].str.len().fillna(0)
    il = spdi.str[3].str.len().fillna(0)
    X = pd.DataFrame({
        "consequence": df.consequence.astype("category"),
        "variant_type": df.variant_type.fillna("wildtype").astype("category"),
        "len_change": il - dl,
        "frameshift": ((il - dl) % 3 != 0).astype(int),
        "gene": (df.gene == "BRCA2").astype(int),
        "position": df.variant_pos.fillna(df.window_start + 250),
    })
    return X


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--out")
    args = ap.parse_args()
    d = load_split(args.data_dir, args.annotation)
    tr, te = pd.concat([d["train"], d["dev"]], ignore_index=True), d["test"]  # baselines need no dev set

    preds = pd.DataFrame({"label": te.label})

    rule = tr[tr.kind == "variant"].groupby("consequence").label.mean().round().astype(int).to_dict()
    rule["wildtype"] = 0
    preds["consequence_rule"] = te.consequence.map(rule).fillna(1).astype(int)
    preds["consequence_rule_prob"] = te.consequence.map(
        tr.groupby("consequence").label.mean()).fillna(0.5)

    kmer = make_pipeline(CountVectorizer(analyzer="char", ngram_range=(3, 6), lowercase=False),
                         MaxAbsScaler(), LogisticRegression(C=0.1, max_iter=3000))
    kmer.fit(tr.sequence, tr.label)
    preds["kmer_logreg_prob"] = kmer.predict_proba(te.sequence)[:, 1]
    preds["kmer_logreg"] = (preds.kmer_logreg_prob > 0.5).astype(int)

    gbm = HistGradientBoostingClassifier(categorical_features="from_dtype", random_state=0)
    Xtr, Xte = annot_features(tr), annot_features(te)
    for c in ["consequence", "variant_type"]:
        cats = pd.api.types.union_categoricals([Xtr[c], Xte[c]]).categories
        Xtr[c], Xte[c] = Xtr[c].cat.set_categories(cats), Xte[c].cat.set_categories(cats)
    gbm.fit(Xtr, tr.label)
    preds["annot_gbm_prob"] = gbm.predict_proba(Xte)[:, 1]
    preds["annot_gbm"] = (preds.annot_gbm_prob > 0.5).astype(int)

    for subset, idx in subsets(te).items():
        print(f"--- {subset}")
        for m in ["consequence_rule", "kmer_logreg", "annot_gbm"]:
            report(f"  {m}", preds.label[idx], preds[m][idx], preds[m + "_prob"][idx])
    if args.out:
        preds.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
