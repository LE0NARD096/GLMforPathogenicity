"""
Variant-level review workbook (not for the rebuttal letter): every BRCA1/2 variant classified in ClinVar after the
training data was frozen (release 2024-12), scored by the multi-gene leakage-controlled model, which was trained
only on ClinVar 2024-12 labels (i.e. on data available before the preprint, 31 July 2025).

Sheets
  Notes            definitions, thresholds, caveats
  Summary          accuracy of the model and of each tool on the same variants, all and after 2025-07-31
  Model right      variants the model calls correctly while >= 1 established tool is wrong or cannot score them
  Model wrong      every model error, with the evidence the model had (neighbouring training labels, consequence
                   class, confidence) and data-driven tags for the likely contributing factors
  All variants     the full table

Tool calls: CADD v1.7 PHRED >= 20; REVEL >= 0.5; AlphaMissense >= 0.564 (likely pathogenic), <= 0.34 (likely
benign), in between ambiguous; GPN-MSA has no clinical threshold: we use the score that maximises balanced
accuracy on the BRCA1/2 SNVs of the leakage-controlled test set (a different set from the one reviewed here).

Usage (from analysis/): python export_variant_review.py --glm_root ~/GLM \
    --out ~/GLM/paper/supplementary/variant_review_multigene.xlsx
"""
import argparse
import os
import re

import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from common import load_split
from rebuttal_numbers import load

PREPRINT = pd.Timestamp("2025-07-31")
WIN = 25  # bp window for the regional training-label context
LAB = {0: "benign", 1: "pathogenic"}
CLASS_RULE = {"frameshift": 1, "nonsense": 1, "splice_site": 1, "synonymous": 0, "intronic": 0, "UTR": 0}


def gpn_threshold(res, scores, mv):
    t = load(res, scores, "split_position_multigene", mv)
    t = t[t.gene.isin(["BRCA1", "BRCA2"]) & t.gpn_msa.notna()]
    fpr, tpr, thr = roc_curve(t.label, t.neg_gpn_msa)
    return -thr[np.argmax(tpr - fpr)]  # call deleterious if gpn_msa <= this value


def training_context(glm):
    sp = load_split(os.path.join(glm, "data", "split_position_multigene"), None)
    t = pd.concat([sp["train"], sp["dev"]])
    t = t[(t.kind == "variant") & t.vcf.notna()].reset_index(drop=True)
    t["pos"] = t.vcf.str.split("-").str[1].astype(int)
    return t


def context(q, t):
    rows = []
    for gene, p in zip(q.gene, q.pos):
        g = t[t.gene == gene]
        d = (g.pos - p).abs()
        i = d.idxmin()
        w = g[d <= WIN]
        same = g[g.pos == p]
        rows.append({
            "nearest training variant": g.loc[i, "hgvs"].split(":")[-1] if isinstance(g.loc[i, "hgvs"], str) else "",
            "nearest training label": LAB[int(g.loc[i, "label"])],
            "distance to nearest (bp)": int(d[i]),
            f"training variants within ±{WIN} bp": len(w),
            f"pathogenic share within ±{WIN} bp": round(w.label.mean(), 2) if len(w) else np.nan,
            "same-position training alleles": "; ".join(f"{h.split(':')[-1]} ({LAB[int(l)]})"
                                                        for h, l in zip(same.hgvs.fillna(""), same.label)),
        })
    return pd.DataFrame(rows, index=q.index)


def tool_calls(d, gpn_thr):
    am = np.where(d.alphamissense >= 0.564, "pathogenic", np.where(d.alphamissense <= 0.34, "benign", "ambiguous"))
    return pd.DataFrame({
        "CADD call": np.where(d.cadd_phred.isna(), "not scored", np.where(d.cadd_phred >= 20, "pathogenic", "benign")),
        "GPN-MSA call": np.where(d.gpn_msa.isna(), "not scored", np.where(d.gpn_msa <= gpn_thr, "pathogenic", "benign")),
        "REVEL call": np.where(d.revel.isna(), "not scored", np.where(d.revel >= 0.5, "pathogenic", "benign")),
        "AlphaMissense call": np.where(d.alphamissense.isna(), "not scored", am),
    }, index=d.index)


def intron_offset(hgvs):
    """Distance into the intron from the nearest exon boundary, from HGVS c.N+k / c.N-k (None if not intronic)."""
    m = re.search(r"c\.-?\*?\d+([+-])(\d+)", str(hgvs))
    return int(m.group(2)) if m else None


def error_factors(r):
    """Data-driven tags for why a call may be wrong; each tag cites the evidence it is based on."""
    f = []
    share = r[f"pathogenic share within ±{WIN} bp"]
    called = r["model call"]
    if r["n_same_disagree"]:
        f.append(f"a different allele at the same position is labelled {called} in training")
    if not np.isnan(share) and ((called == "pathogenic" and share >= 0.7) or (called == "benign" and share <= 0.3)):
        f.append(f"regional training labels point to {called} ({share:.0%} pathogenic within ±{WIN} bp)")
    elif r["distance to nearest (bp)"] <= 5 and r["nearest training label"] == called:
        f.append(f"nearest training variant ({r['distance to nearest (bp)']} bp) is {called}")
    exp = CLASS_RULE.get(r.consequence)
    if exp is not None and LAB[exp] != r["ClinVar now (label)"]:
        cls = r.consequence.replace("_", " ")
        f.append(f"label is atypical for {'an' if cls[0] in 'aeiouU' else 'a'} {cls} variant (mechanism not visible from class)")
    if r.consequence == "missense":
        f.append("missense: model scores regions, not residue-level protein effects (known limitation)")
    off = intron_offset(r.HGVS)
    if off is not None and off <= 20:
        f.append(f"intronic, {off} bp from the exon boundary: non-canonical splice effect (known limitation)")
    if 0.3 <= r["multi-gene p(pathogenic)"] <= 0.7:
        f.append("borderline score (0.3-0.7)")
    if r["tools scoring it"] and r["n tools wrong"] >= max(1, r["tools scoring it"] / 2):
        f.append(f"also missed by {r['n tools wrong']} of {r['tools scoring it']} established tools ({r['tools wrong']}): difficult variant")
    if r.cohort == "former VUS":
        f.append(f"was '{r['ClinVar 2024-12']}' in 2024-12")
    return "; ".join(f) if f else "no specific factor identified"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    res, scores = os.path.join(glm, "results"), os.path.join(glm, "data", "scores")
    mv = pd.read_csv(os.path.join(scores, "myvariant_revel_alphamissense_multigene.csv"))[["vcf", "revel", "alphamissense"]]
    gthr = gpn_threshold(res, scores, mv)

    d = load(res, scores, "temporal_multigene", None)
    d = d.reset_index(drop=True)
    d["pos"] = d.vcf.str.split("-").str[1].astype(int)
    d["last_eval"] = pd.to_datetime(d.last_evaluated_now, format="%b %d, %Y", errors="coerce")
    t = training_context(glm)
    ctx = context(d, t)
    calls = tool_calls(d, gthr)
    truth = d.label.map(LAB)

    out = pd.DataFrame({
        "ClinVar accession": d.accession, "gene": d.gene, "HGVS": d.hgvs, "GRCh38": d.vcf,
        "variant type": d.variant_type, "consequence": d.consequence,
        "cohort": d.cohort.map({"former_VUS": "former VUS", "new": "new submission"}),
        "ClinVar 2024-12": d["clnsig_2024-12"].fillna("not in ClinVar"),
        "ClinVar now": d.clnsig_now, "ClinVar now (label)": truth, "review status now": d.review_now,
        "last evaluated": d.last_eval.dt.date, "evaluated after 2025-07-31": d.last_eval > PREPRINT,
        "multi-gene p(pathogenic)": d.prob.round(3), "model call": d.pred.map(LAB),
        "model correct": d.pred == d.label,
        "confidence": np.where((d.prob > 0.9) | (d.prob < 0.1), "confident", "uncertain"),
        "CADD v1.7": d.cadd_phred, "GPN-MSA": d.gpn_msa, "REVEL": d.revel, "AlphaMissense": d.alphamissense,
    }).join(calls).join(ctx)
    tc = calls.columns
    scored = calls.ne("not scored") & calls.ne("ambiguous")
    out["tools scoring it"] = scored.sum(axis=1)
    out["tools right"] = (scored & calls.eq(truth, axis=0)).sum(axis=1)
    out["tools wrong"] = [", ".join(c.replace(" call", "") for c in tc if r[c] in ("pathogenic", "benign")
                                    and r[c] != r["ClinVar now (label)"]) for _, r in out.iterrows()]
    out["tools ambiguous or not scoring it"] = [", ".join(c.replace(" call", "") for c in tc if r[c] in ("not scored", "ambiguous"))
                                                for _, r in out.iterrows()]
    out["n tools wrong"] = (scored & calls.ne(truth, axis=0)).sum(axis=1)
    same_dis = []
    for _, r in out.iterrows():
        s = r["same-position training alleles"]
        same_dis.append(bool(s) and f"({r['model call']})" in s and r["model call"] != r["ClinVar now (label)"])
    out["n_same_disagree"] = same_dis

    right = out[out["model correct"] & ((out["n tools wrong"] > 0) | (out["tools scoring it"] == 0))].copy()
    right["what the model adds"] = [
        ("no established tool scores this variant" if r["tools scoring it"] == 0 else
         f"{r['n tools wrong']} of {r['tools scoring it']} scoring tools wrong ({r['tools wrong']})")
        + ("; confident call" if r.confidence == "confident" else "")
        for _, r in right.iterrows()]
    wrong = out[~out["model correct"]].copy()
    wrong["likely contributing factors"] = wrong.apply(error_factors, axis=1)

    ctx_cols = list(ctx.columns)
    base = ["ClinVar accession", "gene", "HGVS", "consequence", "variant type", "cohort", "ClinVar 2024-12",
            "ClinVar now", "review status now", "last evaluated", "evaluated after 2025-07-31",
            "multi-gene p(pathogenic)", "model call", "confidence"]
    toolv = ["CADD v1.7", "CADD call", "GPN-MSA", "GPN-MSA call", "REVEL", "REVEL call", "AlphaMissense", "AlphaMissense call"]
    order = lambda x, k: x.sort_values(["cohort", "evaluated after 2025-07-31", k], ascending=[True, False, False])
    right = order(right, "confidence")[base + ["what the model adds", "tools ambiguous or not scoring it"] + toolv + ctx_cols]
    wrong = order(wrong, "confidence")[base + ["likely contributing factors"] + toolv + ctx_cols]

    summ = []
    for sub, sel in [("all post-2024-12 variants", out.index == out.index),
                     ("last evaluated after 2025-07-31", out["evaluated after 2025-07-31"])]:
        for coh in ["former VUS", "new submission", "both"]:
            g = out[sel & ((out.cohort == coh) | (coh == "both"))]
            row = {"variants": sub, "cohort": coh, "n": len(g), "pathogenic": int((g["ClinVar now (label)"] == "pathogenic").sum()),
                   "model accuracy (all variants)": round(g["model correct"].mean(), 3)}
            for c in tc:
                s = g[g[c].isin(["pathogenic", "benign"])]
                name = c.replace(" call", "")
                row[f"{name}: n scored"] = len(s)
                row[f"{name}: accuracy"] = round((s[c] == s["ClinVar now (label)"]).mean(), 3) if len(s) else np.nan
                row[f"model accuracy on the same {name} variants"] = round(s["model correct"].mean(), 3) if len(s) else np.nan
            summ.append(row)
    summ = pd.DataFrame(summ)
    tags = wrong["likely contributing factors"].str.split("; ").explode()
    tags = tags.str.replace(r"\d+ bp from", "N bp from", regex=True).str.replace(r" \(\d+% pathogenic within ±\d+ bp\)", "", regex=True) \
        .str.replace(r"also missed by .*", "also missed by >= half of the scoring tools", regex=True) \
        .str.replace(r"nearest training variant \(\d+ bp\)", "nearest training variant (<= 5 bp)", regex=True) \
        .str.replace(r"was '.*' in 2024-12", "former VUS (uncertain/conflicting in 2024-12)", regex=True)
    factor_counts = tags.value_counts().rename_axis("factor (model errors)").reset_index(name="n of %d errors" % len(wrong))

    notes = pd.DataFrame({"Notes": [
        "Model: DNABERT-2 fine-tuned on 14 HBOC genes, leakage-controlled (position-grouped) split, trained ONLY on ClinVar release 2024-12 labels. It never saw any classification made after December 2024.",
        "Variants: all BRCA1/2 variants absent from the training dataset that received a (likely) benign / (likely) pathogenic classification with >= 2 stars between ClinVar 2024-12 and ClinVar 2026-11.",
        "former VUS = uncertain or conflicting in 2024-12; new submission = not in ClinVar in 2024-12.",
        "'evaluated after 2025-07-31' uses the date of the most recent evaluation reported by ClinVar (a proxy: ClinVar snapshots exist only for 2024-12 and 2026-11).",
        "Model call: pathogenic if p >= 0.5; confident if p > 0.9 or p < 0.1.",
        f"Tool calls: CADD v1.7 PHRED >= 20; REVEL >= 0.5; AlphaMissense >= 0.564 pathogenic, <= 0.34 benign, otherwise ambiguous; GPN-MSA <= {gthr:.2f} (threshold maximising balanced accuracy on the BRCA1/2 SNVs of the leakage-controlled test set). 'not scored': no precomputed score (indels for all tools; non-missense for REVEL/AlphaMissense).",
        f"Training context: nearest labelled training/validation variant of the model, number and pathogenic share of training variants within ±{WIN} bp, and training alleles at the same position (identical sequences were removed from this set).",
        "'Likely contributing factors' are rule-based tags computed from that evidence; they indicate plausible reasons, not a verified mechanism.",
        "Sheet 'Model right': model correct while at least one tool is wrong, ambiguous or unable to score the variant.",
    ]})

    with pd.ExcelWriter(args.out) as w:
        for name, df in [("Notes", notes), ("Summary", summ), ("Error factors", factor_counts), ("Model right", right), ("Model wrong", wrong),
                         ("All variants", out.drop(columns=["n_same_disagree"]))]:
            df.to_excel(w, index=False, sheet_name=name)
            ws = w.sheets[name]
            if name != "Notes":
                ws.freeze_panes = "D2"
            for col in ws.columns:
                width = max(len(str(c.value or "")) for c in col[:80]) + 2
                ws.column_dimensions[col[0].column_letter].width = 160 if name == "Notes" else min(60, max(9, width))
    print(f"GPN-MSA threshold {gthr:.2f}; model right & tool wrong/unscored: {len(right)} "
          f"(former VUS {int((right.cohort == 'former VUS').sum())}); model wrong: {len(wrong)}")
    print(summ.T.to_string())


if __name__ == "__main__":
    main()
