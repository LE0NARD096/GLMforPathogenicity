"""
Steps 3 and 6 of the revision: evaluate a fine-tuned model on its test set (or on an external set),
with bootstrap 95% CIs, subgroup error analysis and comparison against established predictors
on exactly the same variants.

Predictors (standard thresholds):
  CADD v1.7 phred >= 20 | REVEL >= 0.5 | AlphaMissense >= 0.564 (likely pathogenic)
  consequence rule: majority label per consequence in the training data (annotation-based)

Usage:
  test set of a run : python analysis/evaluate.py --run_dir runs/<run> --data_dir data/<split> \
                          --annotation data/hf_glm_for_BRCA_annotation.csv --scores data/scores
  external set      : python analysis/evaluate.py --predictions results/temporal_repro.csv \
                          --annotation data/hf_glm_for_BRCA_annotation.csv --scores data/scores
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

from common import HARD, load_split, report


def load_run(run_dir, data_dir, annotation):
    pred = pd.read_csv(glob.glob(os.path.join(run_dir, "results", "*", "test_predictions.csv"))[0])
    test = load_split(data_dir, annotation)["test"]
    assert (pred.label.values == test.label.values).all(), "prediction rows do not match test.csv"
    test["prob"] = pred.prob_1.values
    test["pred"] = pred.predicted_class.values
    return test


def load_external(path):
    d = pd.read_csv(path)
    d["prob"], d["pred"] = d.prob_pathogenic, d.predicted_class
    d["kind"] = "variant"
    return d


def attach_scores(df, scores_dir, annotation):
    cadd = pd.read_csv(os.path.join(scores_dir, "CADD_v1.7_GRCh38_BRCA_SNVs.tsv"), sep="\t", dtype={"chrom": str})
    cadd["vcf"] = cadd.chrom + "-" + cadd.pos.astype(str) + "-" + cadd.ref + "-" + cadd.alt
    mv = pd.read_csv(os.path.join(scores_dir, "myvariant_revel_alphamissense.csv"))
    df = df.merge(cadd[["vcf", "cadd_phred"]], on="vcf", how="left").merge(mv, on="vcf", how="left")
    ann = pd.read_csv(annotation, low_memory=False)
    ann = ann[ann.kind == "variant"]
    rule = ann[ann.split != "test"].groupby("consequence").label.mean()
    df["rule_prob"] = df.consequence.map(rule).fillna(0.5).where(df.kind == "variant", 0.0)
    return df


def compare_tools(df, title):
    tools = {"cadd_phred": 20, "revel": 0.5, "alphamissense": 0.564, "rule_prob": 0.5}
    for name, sub, cols in [
        ("SNVs (CADD available)", df[df.cadd_phred.notna()], ["cadd_phred", "rule_prob"]),
        ("missense (all tools available)", df[df.revel.notna() & df.alphamissense.notna() & df.cadd_phred.notna()],
         ["cadd_phred", "revel", "alphamissense", "rule_prob"]),
    ]:
        if len(sub) < 10:
            continue
        print(f"\n--- {title}: {name}")
        report("  fine-tuned model", sub.label, sub.pred, sub.prob)
        for c in cols:
            report(f"  {c} (>= {tools[c]})", sub.label, (sub[c] >= tools[c]).astype(int), sub[c])


def subgroup_table(df):
    d = df.copy()
    d["correct"] = (d.pred == d.label).astype(int)
    label_source = next((d[c] for c in ["clnsig_now", "clnsig_2024-12"] if c in d), None)  # the label being predicted
    if label_source is not None:
        d["certainty"] = np.where(d.kind != "variant", "wild-type",
                                  np.where(label_source.fillna("").str.contains("Likely"), "likely", "definitive"))
    d["stars"] = d.get("stars_2024-12", pd.Series(np.nan, index=d.index))
    d["confident (p>0.9 or <0.1)"] = np.where((d.prob > 0.9) | (d.prob < 0.1), "yes", "no")
    rows = []
    for col in ["consequence", "variant_type", "gene", "certainty", "stars", "confident (p>0.9 or <0.1)"]:
        if col not in d or d[col].isna().all():
            continue
        for val, g in d.groupby(col):
            rng = np.random.default_rng(0)
            boots = [g.correct.values[rng.integers(0, len(g), len(g))].mean() for _ in range(1000)]
            rows.append({"group": col, "value": val, "n": len(g), "pathogenic %": 100 * g.label.mean(),
                         "accuracy": g.correct.mean(), "ci_low": np.percentile(boots, 2.5),
                         "ci_high": np.percentile(boots, 97.5), "errors": int((1 - g.correct).sum())})
    t = pd.DataFrame(rows)
    with pd.option_context("display.width", 200, "display.max_rows", 200, "display.float_format", "{:.3f}".format):
        print(t.to_string(index=False))
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir")
    ap.add_argument("--data_dir")
    ap.add_argument("--predictions")
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--scores", required=True)
    ap.add_argument("--out_prefix")
    args = ap.parse_args()

    df = load_run(args.run_dir, args.data_dir, args.annotation) if args.run_dir else load_external(args.predictions)
    df = attach_scores(df, args.scores, args.annotation)
    title = os.path.basename(os.path.normpath(args.run_dir or args.predictions))

    print(f"=== {title}")
    report("all", df.label, df.pred, df.prob)
    report("variants only", df.label[df.kind == "variant"], df.pred[df.kind == "variant"], df.prob[df.kind == "variant"])
    h = df.consequence.isin(HARD)
    report("hard (missense/splice-region/...)", df.label[h], df.pred[h], df.prob[h])
    if "cohort" in df:
        for c, g in df.groupby("cohort"):
            report(f"cohort {c}", g.label, g.pred, g.prob)
    compare_tools(df, title)
    print(f"\n--- subgroups ({title})")
    t = subgroup_table(df)
    if args.out_prefix:
        t.to_csv(args.out_prefix + "_subgroups.csv", index=False)
        df.to_csv(args.out_prefix + "_predictions_annotated.csv", index=False)


if __name__ == "__main__":
    main()
