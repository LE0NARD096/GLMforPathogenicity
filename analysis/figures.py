"""
Rebuttal figures from the revision analyses (reads GLM/results/*_predictions_annotated.csv).

  fig1_evaluation_ladder   accuracy on real variants under increasingly strict evaluations, vs copying
                           the label of the nearest training variant (R1 #2)
  fig2_where_model_helps   accuracy per consequence on the leakage-controlled split: model vs
                           consequence rule (R2 M4, R3)
  fig3_confidence_triage   accuracy vs fraction of variants retained when ranking by model confidence,
                           on variants classified after the dataset (use case: VUS triage)
  fig4_coverage            share of variants each predictor can score + model accuracy per class
                           on the temporal set (use case: one model for every variant type)
  fig5_functional_assay    ROC-AUC on BRCA1 SGE missense variants (R1 #3, limitation)

Usage: python analysis/figures.py --results ../results --data ../data --out ../results/figures
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from common import load_split

# reference palette (dataviz skill): categorical slots 1-2, neutral greys, text inks
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
GREY, LIGHT = "#8a8985", "#d6d5d0"
INK, INK2 = "#0b0b0b", "#52514e"
RNG = np.random.default_rng(0)

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.edgecolor": LIGHT, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ecebe7",
    "grid.linewidth": 0.6, "axes.axisbelow": True, "text.color": INK, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "figure.facecolor": "white",
})


def boot(values, stat=np.mean, n=1000):
    values = np.asarray(values)
    b = [stat(values[RNG.integers(0, len(values), len(values))]) for _ in range(n)]
    return np.percentile(b, [2.5, 97.5])


def boot_auc(y, s, n=1000):
    y, s = np.asarray(y), np.asarray(s)
    out = []
    for _ in range(n):
        i = RNG.integers(0, len(y), len(y))
        if len(np.unique(y[i])) == 2:
            out.append(roc_auc_score(y[i], s[i]))
    return np.percentile(out, [2.5, 97.5])


def chrom_pos(vcf):
    p = vcf.str.split("-")
    return p.str[0], p.str[1].astype(float)


def nearest_label(test, train):
    """Label of the closest training variant (same chromosome) for every test variant."""
    tc, tp = chrom_pos(train.vcf)
    out = []
    for c, p in zip(*chrom_pos(test.vcf)):
        m = (tc == c).values
        out.append(train.label.values[m][np.argmin(np.abs(tp.values[m] - p))])
    return np.array(out)


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"))
    plt.close(fig)
    print("wrote", name)


def fig1(res, data, ann, out):
    rows = []
    for label, pred_file, split_dir in [
        ("Random split\n(paper)", "repro_test", "hf_glm_for_BRCA"),
        ("Position-grouped\nsplit", "split_position", "split_position"),
        ("Classified after\nthe dataset", "temporal_repro", "hf_glm_for_BRCA"),
        ("5 kb region-\nblocked split", "split_block5kb", "split_block5kb"),
    ]:
        d = pd.read_csv(os.path.join(res, f"{pred_file}_predictions_annotated.csv"), low_memory=False)
        d = d[(d.kind == "variant") & d.vcf.notna()]
        tr = load_split(os.path.join(data, split_dir), ann)["train"]
        tr = tr[(tr.kind == "variant") & tr.vcf.notna()]
        ok = (d.pred == d.label).values
        nn = nearest_label(d, tr) == d.label.values
        rows.append((label, ok.mean(), *boot(ok), nn.mean(), *boot(nn), len(d)))
    t = pd.DataFrame(rows, columns=["setting", "model", "lo", "hi", "nn", "nlo", "nhi", "n"])

    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    x = np.arange(len(t))
    ax.axhline(0.5, color=GREY, lw=0.8, ls=(0, (2, 2)))
    ax.text(-0.4, 0.505, "chance", color=INK2, fontsize=8, ha="left", va="bottom")
    ax.errorbar(x + 0.1, t.nn, yerr=[t.nn - t.nlo, t.nhi - t.nn], fmt="o", ms=7, mfc="white", mec=GREY,
                ecolor=GREY, elinewidth=1.2, capsize=0, label="Copy label of nearest training variant")
    ax.errorbar(x - 0.1, t.model, yerr=[t.model - t.lo, t.hi - t.model], fmt="o", ms=8, color=BLUE,
                mec="white", mew=1.5, elinewidth=1.6, capsize=0, label="DNABERT-2 (fine-tuned)")
    for i, r in t.iterrows():
        ax.text(i - 0.22, r.model, f"{r.model:.2f}", ha="right", va="center", fontsize=8.5, color=INK)
        ax.text(i + 0.22, r.nn, f"{r.nn:.2f}", ha="left", va="center", fontsize=8, color=INK2)
    ax.set_xticks(x, [f"{s}\nn={n}" for s, n in zip(t.setting, t.n)])
    ax.set_ylim(0.4, 1.0)
    ax.set_ylabel("Accuracy on real variants (95% CI)")
    ax.set_title("Performance under stricter evaluations")
    fig.text(0.55, -0.12, "more overlap with training data  \u2192  less overlap with training data",
             ha="center", fontsize=8, color=INK2)
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(axis="x", visible=False)
    save(fig, out, "fig1_evaluation_ladder")
    return t


def fig2(res, out):
    d = pd.read_csv(os.path.join(res, "split_position_predictions_annotated.csv"), low_memory=False)
    d = d[d.kind == "variant"]
    d["rule"] = (d.rule_prob >= 0.5).astype(int)
    names = {"frameshift": "Frameshift", "nonsense": "Nonsense", "synonymous": "Synonymous",
             "intronic": "Intronic", "splice_site": "Canonical splice site", "missense": "Missense",
             "splice_region": "Splice region", "inframe_indel": "In-frame indel"}
    g = d[d.consequence.isin(names)].groupby("consequence").apply(
        lambda x: pd.Series({"n": len(x), "model": (x.pred == x.label).mean(),
                             "rule": (x.rule == x.label).mean(), "path": x.label.mean()}))
    g = g[g.n >= 10]
    g["hard"] = g.index.isin(["missense", "splice_region", "inframe_indel"])
    g = g.sort_values(["hard", "rule"], ascending=[True, True])

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    y = np.arange(len(g))
    for i, (c, r) in enumerate(g.iterrows()):
        ax.plot([r.rule, r.model], [i, i], color=LIGHT, lw=2.5, solid_capstyle="round", zorder=1)
    ax.scatter(g.rule, y, s=55, color="white", edgecolor=GREY, lw=1.6, zorder=2,
               label="Consequence rule (majority label per class, from annotation)")
    ax.scatter(g.model, y, s=60, color=BLUE, edgecolor="white", lw=1.2, zorder=3,
               label="DNABERT-2 (raw sequence only)")
    for i, (c, r) in enumerate(g.iterrows()):
        if abs(r.model - r.rule) < 0.01:
            ax.text(r.model - 0.03, i, "tie", ha="right", va="center", fontsize=8, color=INK2)
    nh = int((~g.hard).sum())
    ax.axhspan(nh - 0.5, len(g) - 0.5, color="#eef4fc", zorder=0)
    ax.text(0.01, len(g) - 0.6, "label not decided by consequence", fontsize=8, color=BLUE, va="top",
            transform=ax.get_yaxis_transform())
    ax.set_yticks(y, [f"{names[c]}  (n={int(r.n)}, {100 * r.path:.0f}% path.)" for c, r in g.iterrows()])
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Accuracy, position-grouped test set")
    ax.set_title("Where the sequence model adds information")
    ax.legend(loc="lower center", bbox_to_anchor=(0.4, -0.36), ncol=1, fontsize=8)
    ax.grid(axis="y", visible=False)
    save(fig, out, "fig2_where_model_helps")
    return g


def selective(d, score, thr):
    conf = np.abs(score - thr)
    order = np.argsort(-conf)
    correct = ((score >= thr).astype(int) == d.label.values)[order]
    cov = np.arange(1, len(d) + 1) / len(d)
    return cov, np.cumsum(correct) / np.arange(1, len(d) + 1)


def fig3(res, out, run="temporal_multigene"):
    t = pd.read_csv(os.path.join(res, f"{run}_predictions_annotated.csv"))
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    stats = {}
    for cohort, color, lab in [("former_VUS", BLUE, "Former VUS, reclassified after 2024-12"),
                               ("new", ORANGE, "New submissions after 2024-12")]:
        d = t[t.cohort == cohort]
        cov, acc = selective(d, d.prob.values, 0.5)
        m = cov >= 0.1
        ax.plot(cov[m], acc[m], color=color, lw=2, label=f"{lab} (n={len(d)})")
        k = np.searchsorted(cov, 0.4)
        stats[cohort] = (acc[k], acc[-1])
        ax.plot(cov[k], acc[k], "o", color=color, ms=7, mec="white", mew=1.5)
        ax.annotate(f"{acc[k]:.2f}", (cov[k], acc[k]), xytext=(0, 9), textcoords="offset points",
                    ha="center", fontsize=8.5)
        ax.annotate(f"{acc[-1]:.2f}", (1, acc[-1]), xytext=(5, 0), textcoords="offset points",
                    va="center", fontsize=8.5)
    ax.axvline(0.4, color=GREY, lw=0.8, ls=(0, (2, 2)))
    ax.text(0.41, 0.61, "40% most confident predictions", fontsize=8, color=INK2, va="bottom")
    ax.set_xlim(0.1, 1.04)
    ax.set_ylim(0.6, 1.0)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_xlabel("Variants retained, ranked by model confidence |p − 0.5|")
    ax.set_ylabel("Accuracy on retained variants")
    ax.set_title("Model confidence ranks variants for curation")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, fontsize=8)
    save(fig, out, "fig3_confidence_triage")
    return stats


def fig4(res, out, run="temporal_multigene"):
    t = pd.read_csv(os.path.join(res, f"{run}_predictions_annotated.csv"))
    cov = pd.Series({
        "DNABERT-2": 1.0,
        "CADD v1.7\n(precomputed SNVs)": t.cadd_phred.notna().mean(),
        "REVEL": t.revel.notna().mean(),
        "AlphaMissense": t.alphamissense.notna().mean(),
    })
    names = {"frameshift": "Frameshift", "nonsense": "Nonsense", "synonymous": "Synonymous",
             "intronic": "Intronic", "splice_region": "Splice region", "missense": "Missense"}
    g = t[t.consequence.isin(names)].groupby("consequence").apply(
        lambda x: pd.Series({"n": len(x), "acc": (x.pred == x.label).mean(),
                             "lo": boot((x.pred == x.label).values)[0],
                             "hi": boot((x.pred == x.label).values)[1],
                             "am": x.alphamissense.notna().mean()})).sort_values("acc")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.75})
    y = np.arange(len(cov))[::-1]
    a1.barh(y, cov.values, height=0.55, color=[BLUE] + [GREY] * 3)
    for yi, v in zip(y, cov.values):
        a1.text(v + 0.02, yi, f"{v:.0%}", va="center", fontsize=8.5)
    a1.set_yticks(y, cov.index)
    a1.set_xlim(0, 1.18)
    a1.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    a1.set_xlabel("Share of variants scored")
    a1.set_title("Variants scored (n=386)")
    a1.grid(axis="y", visible=False)

    y2 = np.arange(len(g))
    a2.errorbar(g.acc, y2, xerr=[g.acc - g.lo, g.hi - g.acc], fmt="o", color=BLUE, ms=7, mec="white",
                mew=1.2, elinewidth=1.4)
    for yi, (c, r) in zip(y2, g.iterrows()):
        a2.text(1.03, yi, "AM/REVEL ✓" if r.am > 0.5 else "AM/REVEL —", va="center", fontsize=7.5,
                color=INK2, transform=a2.get_yaxis_transform())
    a2.set_yticks(y2, [f"{names[c]} (n={int(r.n)})" for c, r in g.iterrows()])
    a2.set_xlim(0.4, 1.0)
    a2.set_xlabel("DNABERT-2 accuracy (95% CI)")
    a2.set_title("One model for every variant class")
    a2.grid(axis="y", visible=False)
    save(fig, out, "fig4_coverage")
    return cov, g


def fig5(res, out):
    rows = []
    for name, f, col, ours in [("DNABERT-2", "sge_repro", "prob", True),
                               ("Nucleotide Transformer v2", "sge_nt", "prob", True),
                               ("CADD v1.7", "sge_repro", "cadd_phred", False),
                               ("REVEL", "sge_repro", "revel", False),
                               ("AlphaMissense", "sge_repro", "alphamissense", False)]:
        d = pd.read_csv(os.path.join(res, f"{f}_predictions_annotated.csv"))
        d = d[(d.consequence == "missense") & d.revel.notna() & d.alphamissense.notna() & d.cadd_phred.notna()]
        rows.append((name, roc_auc_score(d.label, d[col]), *boot_auc(d.label, d[col]), ours, len(d)))
    t = pd.DataFrame(rows, columns=["tool", "auc", "lo", "hi", "ours", "n"])

    fig, ax = plt.subplots(figsize=(6.0, 2.8))
    y = np.arange(len(t))[::-1]
    ax.barh(y, t.auc - 0.5, left=0.5, height=0.55, color=[BLUE if o else GREY for o in t.ours])
    ax.errorbar(t.auc, y, xerr=[t.auc - t.lo, t.hi - t.auc], fmt="none", ecolor=INK2, elinewidth=1)
    for yi, r in zip(y, t.itertuples()):
        ax.text(r.hi + 0.01, yi, f"{r.auc:.2f}", va="center", fontsize=8.5)
    ax.axvline(0.5, color=INK2, lw=0.8)
    ax.set_yticks(y, t.tool)
    ax.set_xlim(0.45, 1.0)
    ax.set_xlabel(f"ROC-AUC vs functional class (n={t.n[0]} missense SNVs, 0.5 = chance)")
    ax.set_title("BRCA1 saturation genome editing (Findlay 2018)")
    ax.grid(axis="y", visible=False)
    save(fig, out, "fig5_functional_assay")
    return t


def fig6(res, data, out):
    """Multi-gene training: per-class accuracy on the identical BRCA1/2 test set + per-gene gain over nearest label."""
    from compare_multigene import nearest_train
    t = pd.read_csv(os.path.join(res, "multigene_vs_brcaonly_by_consequence.csv")).sort_values("multi-gene acc")
    m = pd.read_csv(os.path.join(res, "split_position_multigene_predictions_annotated.csv"), low_memory=False)
    tr = pd.read_csv(os.path.join(data, "split_position_multigene", "train_annotation.csv"), low_memory=False)
    m["dist"], m["nn"] = nearest_train(m, tr)
    v = m[m.kind == "variant"]
    g = v.groupby("gene").apply(lambda d: pd.Series({"model": (d.pred == d.label).mean(),
                                                    "nearest": (d.nn == d.label).mean()}), include_groups=False)
    g["n_train"] = tr[tr.kind == "variant"].groupby("gene").size()

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.4), gridspec_kw={"width_ratios": [1, 1.1], "wspace": 0.45})
    y = np.arange(len(t))
    names = {"splice_site": "canonical splice", "splice_region": "splice region", "wildtype": "wild-type window"}
    for yi, r in zip(y, t.itertuples()):
        a1.plot([r[4], r[5]], [yi, yi], color=LIGHT, lw=2.5, zorder=1)
    a1.scatter(t["BRCA-only acc"], y, color=GREY, s=28, zorder=2, label="BRCA1/2 only")
    a1.scatter(t["multi-gene acc"], y, color=BLUE, s=34, zorder=3, label="+ 12 HBOC genes")
    a1.set_yticks(y, [f"{names.get(c, c)} (n={n})" for c, n in zip(t.consequence, t.n)])
    a1.set_xlabel("accuracy, identical BRCA1/2 test set")
    a1.set_title("Training on more genes")
    a1.legend(loc="lower right", fontsize=7.5)
    a1.grid(axis="y", visible=False)

    gain = g.model - g.nearest
    a2.scatter(g.n_train, gain, color=[ORANGE if x in ("BRCA1", "BRCA2") else BLUE for x in g.index], s=30, zorder=3)
    for gene, r in g.iterrows():
        a2.annotate(gene, (r.n_train, r.model - r.nearest), xytext=(4, 2), textcoords="offset points", fontsize=7, color=INK2)
    a2.set_xscale("log")
    a2.set_xticks([250, 500, 1000, 2000, 4000], ["250", "500", "1,000", "2,000", "4,000"])
    a2.xaxis.set_minor_formatter(plt.NullFormatter())
    a2.axhline(0, color=INK2, lw=0.8)
    a2.set_xlabel("labelled training variants in the gene (log)")
    a2.set_ylabel("model accuracy − nearest-label copy")
    a2.set_title("Gain over neighbour labels grows with annotation")
    save(fig, out, "fig6_multigene")
    return g.assign(gain=gain)


def fig7(res, data, out):
    """ROC-AUC of every predictor on identical variants, leakage-controlled multi-gene test set and BRCA1 SGE."""
    from rebuttal_numbers import load
    scores = os.path.join(data, "scores")
    mv = pd.read_csv(os.path.join(scores, "myvariant_revel_alphamissense_multigene.csv"))[["vcf", "revel", "alphamissense"]]
    m = load(res, scores, "split_position_multigene", mv)
    sge = load(res, scores, "sge_multigene", None)
    seen = pd.concat([pd.read_csv(os.path.join(data, "split_position_multigene", f"{x}_annotation.csv"), usecols=["vcf"])
                      for x in ["train", "dev"]]).vcf
    sge = sge[~sge.vcf.isin(seen)]  # SNVs never seen in training/validation
    brca = m.gene.isin(["BRCA1", "BRCA2"])
    full = lambda d: d.cadd_phred.notna() & d.gpn_msa.notna()
    mis = lambda d: full(d) & (d.consequence == "missense") & d.revel.notna() & d.alphamissense.notna()
    sets = [("BRCA1/2 SNVs", m[brca & full(m)]), ("12 new genes, SNVs", m[~brca & full(m)]),
            ("BRCA1/2 + new genes,\nmissense", m[mis(m)]), ("BRCA1 SGE missense\n(functional assay)", sge[mis(sge)])]
    tools = [("fine-tuned DNABERT-2 (multi-gene)", "prob", BLUE), ("GPN-MSA (zero-shot DNA LM)", "neg_gpn_msa", AQUA),
             ("CADD v1.7", "cadd_phred", GREY), ("REVEL", "revel", "#b5b4af"), ("AlphaMissense", "alphamissense", INK2)]
    fig, ax = plt.subplots(figsize=(8.2, 3.3))
    w = 0.16
    rows = []
    for i, (sname, d) in enumerate(sets):
        for j, (tname, col, c) in enumerate(tools):
            if "SNVs" in sname and col in ("revel", "alphamissense"):
                continue
            a = roc_auc_score(d.label, d[col])
            lo, hi = boot_auc(d.label, d[col])
            x = i + (j - 2) * w
            ax.bar(x, a - 0.5, bottom=0.5, width=w * 0.9, color=c, label=tname if i == 2 else None)
            ax.errorbar(x, a, yerr=[[a - lo], [hi - a]], fmt="none", ecolor=INK, elinewidth=0.8)
            rows.append((sname.replace("\n", " "), tname, len(d), a, lo, hi))
    ax.set_xticks(range(len(sets)), [f"{s}\n(n={len(d)})" for s, d in sets], fontsize=8)
    ax.set_ylim(0.5, 1.02)
    ax.set_ylabel("ROC-AUC (95% CI)")
    ax.set_title("All predictors on identical variants (position-grouped test set)")
    ax.legend(ncol=5, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    ax.grid(axis="x", visible=False)
    save(fig, out, "fig7_tools_same_variants")
    return pd.DataFrame(rows, columns=["set", "tool", "n", "auc", "lo", "hi"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*", help="e.g. fig6 fig7")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    if args.only:
        for f in args.only:
            r = globals()[f](args.results, args.out) if f in ("fig3", "fig4") else globals()[f](args.results, args.data, args.out)
            print(r)
        return
    ann = os.path.join(args.data, "hf_glm_for_BRCA_annotation.csv")
    print(fig1(args.results, args.data, ann, args.out).round(3).to_string())
    print(fig2(args.results, args.out).round(3).to_string())
    print(fig3(args.results, args.out))
    c, g = fig4(args.results, args.out)
    print(c.round(3).to_string(), g.round(3).to_string(), sep="\n")
    print(fig5(args.results, args.out).round(3).to_string())


if __name__ == "__main__":
    main()
