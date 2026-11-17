"""
Highlight case for the rebuttal: a former VUS resolved after the dataset release, scored correctly by the
model and missed by CADD and GPN-MSA. In-silico saturation mutagenesis (every SNV within +-W bp) with the
original random-split model and the multi-gene model, against training labels, CADD v1.7 and GPN-MSA.

Usage (from analysis/): python case_highlight.py --glm_root ~/GLM --vcf 17-43049200-A-C \
    --title "BRCA1 c.5333-6T>G ..." \
    --contrast 17-43049205-C-T --out ../../results/case_studies_multigene
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam

from case_studies import (CLASS_COLOR, GREY, INK, INK2, LIGHT, ORANGE, Transcript, load_transcript,
                          window_snvs)
from annotate_dataset import load_references
from common import load_split
from fetch_snv_scores import SOURCES
from predict import load_model, predict

REV = "7bce263b15377fc15361f52cfab88f8b586abda0"
MODELS = [("random-split model\n(original, ClinVar 2024-12)", "repro_BRCATOT_500bp", "hf_glm_for_BRCA"),
          ("multi-gene model\n(leakage-controlled)", "split_position_multigene", "split_position_multigene")]


def train_labels(glm, split_dir, gene):
    tr = load_split(os.path.join(glm, "data", split_dir), os.path.join(glm, "data", "hf_glm_for_BRCA_annotation.csv"))["train"]
    tr = tr[(tr.kind == "variant") & tr.vcf.notna() & (tr.gene == gene)].copy()
    tr["pos"] = tr.vcf.str.split("-").str[1].astype(int)
    return tr


def remote_scores(snv):
    out = {}
    chrom = snv.vcf.iloc[0].split("-")[0]
    for name, (url, col) in SOURCES.items():
        tbx = pysam.TabixFile(url, index=url + ".tbi")
        d = {}
        for line in tbx.fetch(chrom, int(snv.pos.min()) - 1, int(snv.pos.max())):
            f = line.split("\t")
            d[f"{f[0]}-{f[1]}-{f[2]}-{f[3]}"] = float(f[col])
        out[name] = snv.vcf.map(d)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--title", required=True)
    ap.add_argument("--gene", default="BRCA1")
    ap.add_argument("--window", type=int, default=40)
    ap.add_argument("--contrast", help="vcf of a labelled test variant to mark with a square")
    ap.add_argument("--contrast_label", default="")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    refs = load_references(os.path.join(glm, "data", "reference"))
    tx = Transcript(load_transcript(args.gene, os.path.join(glm, "data", "reference")), *refs[args.gene])
    center = int(args.vcf.split("-")[1])
    snv = window_snvs(tx, args.gene, center, args.window)
    for _, run, _ in MODELS:
        snv[run] = predict(*load_model(os.path.join(glm, "runs", run), "zhihan1996/DNABERT-2-117M", REV, "cuda"),
                           snv.sequence.values, "cuda")
    sc = remote_scores(snv)
    snv["cadd"], snv["neg_gpn_msa"] = sc["cadd_phred"], -sc["gpn_msa"]
    snv["rel"] = (snv.pos - center) * tx.strand
    snv.drop(columns="sequence").to_csv(os.path.join(args.out, "case_highlight_snvs.csv"), index=False)
    case = snv[snv.vcf == args.vcf].iloc[0]
    if args.contrast:
        print("contrast:", snv[snv.vcf == args.contrast][[r for _, r, _ in MODELS] + ["cadd", "neg_gpn_msa"]].round(3).to_dict("records"))
    print("case:", case[[r for _, r, _ in MODELS] + ["cadd", "neg_gpn_msa"]].to_dict())
    for col in [r for _, r, _ in MODELS] + ["cadd", "neg_gpn_msa"]:
        print(f"  {col:26s} percentile of case among the {len(snv)} window SNVs: {(snv[col] < case[col]).mean():.2f}")

    x = lambda g: (np.asarray(g) - center) * tx.strand
    tracks = [(f"{lab}\np(pathogenic)", run, 0.5, (-0.03, 1.03)) for lab, run, _ in MODELS] + \
             [("CADD v1.7\nphred", "cadd", 20, None), ("GPN-MSA\n(−score, higher =\nmore deleterious)", "neg_gpn_msa", None, None)]
    n = 2 + len(tracks)
    fig, axs = plt.subplots(n, 1, figsize=(7.4, 1.0 + 1.3 * n), sharex=True,
                            gridspec_kw={"height_ratios": [0.45, 0.9] + [1.5] * len(tracks), "hspace": 0.3})
    a = axs[0]
    a.axhline(0, color=GREY, lw=1)
    for e0, e1 in tx.exons:
        lo, hi = sorted(x([e0, e1]))
        if hi < -args.window - 5 or lo > args.window + 5:
            continue
        a.add_patch(plt.Rectangle((lo - 0.5, -0.5), hi - lo + 1, 1.0, color=INK2, lw=0))
    a.axvline(0, color=ORANGE, lw=1.2)
    a.set_ylim(-0.8, 0.8); a.set_yticks([]); a.grid(False); a.spines["left"].set_visible(False)
    a.set_title(args.title, loc="left", fontsize=9)
    if args.contrast_label:
        a.text(0.0, -0.35, args.contrast_label, transform=a.transAxes, fontsize=7.5, color=INK2, va="top")

    b = axs[1]
    w = args.window
    for k, (lab, _, split_dir) in enumerate(MODELS):
        t = train_labels(glm, split_dir, args.gene)
        t = t[t.pos.between(center - w, center + w)]
        for l, fc in [(1, INK), (0, "white")]:
            tt = t[t.label == l]
            b.scatter(x(tt.pos), np.full(len(tt), 1 - k + (0.12 if l else -0.12)), s=18, facecolor=fc, edgecolor=INK, lw=0.8)
    b.set_yticks([1, 0], ["random split", "multi-gene"]); b.set_ylim(-0.6, 1.6)
    b.set_ylabel("training labels\n(● path. ○ benign)", rotation=0, ha="right", va="center", fontsize=7.5)
    b.grid(axis="y", visible=False)

    for ax, (lab, col, thr, lim) in zip(axs[2:], tracks):
        for grp, color in CLASS_COLOR.items():
            g = snv[snv.group == grp]
            ax.scatter(g.rel, g[col], s=9, color=color, lw=0, alpha=0.85, label=grp)
        ax.scatter([case.rel], [case[col]], s=80, facecolor="none", edgecolor=INK, lw=1.5, zorder=5)
        if args.contrast:
            c = snv[snv.vcf == args.contrast].iloc[0]
            ax.scatter([c.rel], [c[col]], s=80, marker="s", facecolor="none", edgecolor=INK, lw=1.2, zorder=5)
        if thr is not None:
            ax.axhline(thr, color=GREY, lw=0.8, ls=(0, (2, 2)))
        if lim:
            ax.set_ylim(*lim)
        ax.set_ylabel(lab, rotation=0, ha="right", va="center", fontsize=7.5)
    axs[2].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7.5, markerscale=1.6, handletextpad=0.2)
    axs[-1].set_xlabel("position relative to the case variant (bp, transcript 5'→3')")
    axs[-1].set_xlim(-w - 2, w + 2)
    for ax in axs:
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
        ax.spines["left"].set_color(LIGHT); ax.spines["bottom"].set_color(LIGHT)
    fig.savefig(os.path.join(args.out, "case_highlight.png"), dpi=250, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
