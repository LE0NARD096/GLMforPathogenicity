"""Shared helpers for the revision analyses: loading splits with their annotation, metrics with
bootstrap confidence intervals, subgroup definitions."""
import os

import numpy as np
import pandas as pd
from sklearn import metrics as skm

HARD = ["missense", "splice_region", "inframe_indel", "start_lost"]  # consequence does not decide the label


def load_split(data_dir, annotation_csv):
    """Return {split: DataFrame(sequence, label, + annotation columns)} for a split directory.
    Works for the original HF split, for the ones written by make_splits.py (split_manifest.csv) and
    for self-annotated splits (<split>_annotation.csv, e.g. build_multigene_dataset.py)."""
    if os.path.exists(os.path.join(data_dir, "train_annotation.csv")):
        return {s: pd.concat([pd.read_csv(os.path.join(data_dir, f"{s}.csv")),
                              pd.read_csv(os.path.join(data_dir, f"{s}_annotation.csv"), low_memory=False)
                              .drop(columns="label")], axis=1) for s in ["train", "dev", "test"]}
    ann = pd.read_csv(annotation_csv, low_memory=False)
    manifest_path = os.path.join(data_dir, "split_manifest.csv")
    out = {}
    for s in ["train", "dev", "test"]:
        seqs = pd.read_csv(os.path.join(data_dir, f"{s}.csv"))
        if os.path.exists(manifest_path):
            man = pd.read_csv(manifest_path)
            man = man[man.split == s].reset_index(drop=True)
            key = man[["orig_split", "idx"]].rename(columns={"orig_split": "split"})
        else:
            key = pd.DataFrame({"split": s, "idx": np.arange(len(seqs))})
        a = key.merge(ann.drop(columns="label"), on=["split", "idx"], how="left", validate="1:1")
        if len(a) != len(seqs):  # e.g. split_noWT: filter annotation by kind
            a = ann[(ann.split == s)]
            a = a[a.kind != "WT"].reset_index(drop=True) if len(a) != len(seqs) else a.reset_index(drop=True)
        df = pd.concat([seqs.reset_index(drop=True), a.drop(columns=["split", "idx"]).reset_index(drop=True)], axis=1)
        df["consequence"] = df.consequence.where(df.kind == "variant", "wildtype")
        out[s] = df
    return out


def binary_metrics(y, pred, prob=None):
    y, pred = np.asarray(y), np.asarray(pred)
    r = {"n": len(y), "acc": skm.accuracy_score(y, pred)}
    if len(np.unique(y)) == 2:
        tn, fp, fn, tp = skm.confusion_matrix(y, pred, labels=[0, 1]).ravel()
        r.update(mcc=skm.matthews_corrcoef(y, pred), sens=tp / (tp + fn), spec=tn / (tn + fp),
                 f1=skm.f1_score(y, pred, average="macro"))
        if prob is not None:
            r["auc"] = skm.roc_auc_score(y, prob)
    return r


def bootstrap_ci(y, pred, prob=None, n=2000, seed=0):
    """95% percentile bootstrap CI for accuracy, MCC and AUC."""
    y, pred = np.asarray(y), np.asarray(pred)
    prob = None if prob is None else np.asarray(prob)
    rng = np.random.default_rng(seed)
    acc, mcc, auc = [], [], []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        acc.append(skm.accuracy_score(y[i], pred[i]))
        if len(np.unique(y[i])) == 2:
            mcc.append(skm.matthews_corrcoef(y[i], pred[i]))
            if prob is not None:
                auc.append(skm.roc_auc_score(y[i], prob[i]))
    ci = lambda v: (np.percentile(v, 2.5), np.percentile(v, 97.5)) if v else (np.nan, np.nan)
    return {"acc_ci": ci(acc), "mcc_ci": ci(mcc), "auc_ci": ci(auc)}


def report(name, y, pred, prob=None, ci=True):
    r = binary_metrics(y, pred, prob)
    if ci:
        r.update(bootstrap_ci(y, pred, prob))
    fmt = lambda k: (f"{r[k]:.3f}" + (f" [{r[k + '_ci'][0]:.3f}-{r[k + '_ci'][1]:.3f}]" if ci and k + "_ci" in r else "")
                     if k in r else "  -  ")
    print(f"{name:34s} n={r['n']:5d}  acc {fmt('acc')}  mcc {fmt('mcc')}  auc {fmt('auc')}"
          + (f"  sens {r['sens']:.3f} spec {r['spec']:.3f}" if "sens" in r else ""))
    return r


def subsets(df):
    """Standard evaluation subsets used throughout the revision."""
    return {
        "all": df.index,
        "variants only": df.index[df.kind == "variant"],
        "hard (missense/splice-region/...)": df.index[df.consequence.isin(HARD)],
    }
