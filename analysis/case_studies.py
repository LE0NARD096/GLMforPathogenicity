"""
Case studies: in-silico saturation mutagenesis around selected variants.

For every possible SNV within +-W bp of a case variant, the 500bp sequence is built exactly as in
training and scored with a fine-tuned model. The resulting "model landscape" is plotted against the
transcript structure, the labelled training variants of that model, CADD v1.7 and (BRCA1 RING/BRCT)
saturation genome editing. If the model reads the *change*, its score should separate
loss-of-function, missense and silent SNVs at the same codons; if it reads the *region*, the score
is flat within a window and follows the training labels nearby.

Also writes a global test on all SGE SNVs: how much of each predictor's variance is explained by
position (between-site) vs allele (within-site).

Usage: python analysis/case_studies.py --glm_root ~/GLM --out ~/GLM/results/case_studies
"""
import argparse
import json
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from Bio.Seq import Seq

from annotate_dataset import build_sequence, load_references
from common import load_split
from predict import load_model, predict

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
GREY, LIGHT, INK, INK2 = "#8a8985", "#d6d5d0", "#0b0b0b", "#52514e"
CLASS_COLOR = {"loss-of-function": ORANGE, "missense": BLUE, "no protein change": AQUA}
plt.rcParams.update({
    "font.size": 8.5, "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.edgecolor": LIGHT, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ecebe7",
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 250,
    "savefig.bbox": "tight", "figure.facecolor": "white",
})

TRANSCRIPTS = {"BRCA1": "ENST00000357654", "BRCA2": "ENST00000380152"}
COMP = str.maketrans("ACGT", "TGCA")

CASES = [  # id, title, gene, vcf, model run, split dir, kind
    ("C1", "BRCA2 c.7008-2A>G: canonical splice acceptor called benign", "BRCA2", "13-32354859-A-G",
     "split_position", "split_position", "class"),
    ("C2", "BRCA1 c.4339C>T (p.Gln1447Ter): nonsense in a region never seen in training", "BRCA1",
     "17-43082422-G-A", "split_block5kb", "split_block5kb", "class"),
    ("R1", "BRCA1 c.5509T>G (p.Trp1837Gly): BRCT missense, correctly pathogenic", "BRCA1",
     "17-43045761-A-C", "split_position", "split_position", "region"),
    ("R2", "BRCA1 c.4963T>C (p.Ser1655Pro): former VUS, now pathogenic, missed", "BRCA1",
     "17-43070951-A-G", "split_position", "split_position", "region"),
    ("R3", "BRCA2 c.7521A>G (p.Pro2507=): synonymous in the DNA-binding domain called pathogenic",
     "BRCA2", "13-32356513-A-G", "split_position", "split_position", "region"),
]


# ----------------------------------------------------------------------------- transcript
def load_transcript(gene, ref_dir):
    path = os.path.join(ref_dir, f"{gene}_{TRANSCRIPTS[gene]}_exons.json")
    if not os.path.exists(path):
        tx = requests.get(f"https://rest.ensembl.org/lookup/id/{TRANSCRIPTS[gene]}?expand=1;"
                          "content-type=application/json", timeout=60).json()
        d = {"strand": tx["strand"], "cds": [tx["Translation"]["start"], tx["Translation"]["end"]],
             "exons": [[e["end"], e["start"]] if tx["strand"] == -1 else [e["start"], e["end"]]
                       for e in tx["Exon"]]}
        json.dump(d, open(path, "w"))
    return json.load(open(path))


class Transcript:
    def __init__(self, d, ref, off):
        self.strand = d["strand"]
        ex = [(min(a, b), max(a, b)) for a, b in d["exons"]]
        self.exons = sorted(ex, key=lambda e: e[0] * self.strand)  # transcript order
        self.tx_pos = [g for s, e in self.exons
                       for g in (range(s, e + 1) if self.strand == 1 else range(e, s - 1, -1))]
        self.index = {g: i for i, g in enumerate(self.tx_pos)}
        first, last = (d["cds"][0], d["cds"][1]) if self.strand == 1 else (d["cds"][1], d["cds"][0])
        self.cds0, self.cds1 = self.index[first], self.index[last]
        self.ref, self.off = ref, off
        cds = "".join(self.base(g) for g in self.tx_pos[self.cds0:self.cds1 + 1])
        prot = str(Seq(cds).translate())
        assert prot[0] == "M" and prot[-1] == "*" and "*" not in prot[:-1], "CDS check failed"

    def base(self, g, allele=None):  # base in transcript orientation
        b = allele or self.ref[g - 1 - self.off]
        return b if self.strand == 1 else b.translate(COMP)

    def annotate(self, g, alt):
        """Coarse consequence of a SNV at genomic position g (1-based)."""
        if g in self.index:
            i = self.index[g]
            if not self.cds0 <= i <= self.cds1:
                return "UTR", None
            k, ph = divmod(i - self.cds0, 3)
            codon = [self.base(self.tx_pos[self.cds0 + 3 * k + j]) for j in range(3)]
            mut = codon.copy()
            mut[ph] = self.base(g, alt)
            a, b = str(Seq("".join(codon)).translate()), str(Seq("".join(mut)).translate())
            c = "synonymous" if a == b else "nonsense" if b == "*" else "missense"
            return c, f"{a}{k + 1}{b}"
        # intronic: distance to closest exon boundary
        d = min(min(abs(g - s), abs(g - e)) for s, e in self.exons)
        return ("splice_site" if d <= 2 else "splice_region" if d <= 8 else "intronic"), None


GROUP = {"nonsense": "loss-of-function", "splice_site": "loss-of-function", "missense": "missense",
         "synonymous": "no protein change", "intronic": "no protein change", "UTR": "no protein change",
         "splice_region": "no protein change"}


# ----------------------------------------------------------------------------- data
def window_snvs(tx, gene, center, w):
    rows = []
    for g in range(center - w, center + w + 1):
        r = tx.ref[g - 1 - tx.off]
        for a in "ACGT":
            if a == r:
                continue
            cons, aa = tx.annotate(g, a)
            rows.append({"gene": gene, "pos": g, "ref": r, "alt": a, "vcf": f"{17 if gene == 'BRCA1' else 13}-{g}-{r}-{a}",
                         "consequence": cons, "group": GROUP[cons], "aa": aa,
                         "sequence": build_sequence(tx.ref, tx.off, g - 1, r, a)})
    return pd.DataFrame(rows)


def training_variants(glm, split_dir):
    tr = load_split(os.path.join(glm, "data", split_dir), os.path.join(glm, "data", "hf_glm_for_BRCA_annotation.csv"))["train"]
    tr = tr[(tr.kind == "variant") & tr.vcf.notna()].copy()
    tr["pos"] = tr.vcf.str.split("-").str[1].astype(int)
    return tr


# ----------------------------------------------------------------------------- plotting
def plot_case(case, tx, snv, train, cadd, sge, out):
    cid, title, gene, vcf, run, _, kind = case
    center = int(vcf.split("-")[1])
    s = tx.strand
    x = lambda g: (np.asarray(g) - center) * s  # transcript orientation, case at 0
    w = int(snv.pos.max() - center)
    has_sge = sge is not None and snv.vcf.isin(sge.vcf).sum() > 30
    nrows = 5 if has_sge else 4
    fig, axs = plt.subplots(nrows, 1, figsize=(7.2, 1.25 + 1.45 * nrows), sharex=True,
                            gridspec_kw={"height_ratios": [0.45, 0.8] + [1.6] * (nrows - 2), "hspace": 0.28})

    # A: transcript structure
    a = axs[0]
    a.axhline(0, color=GREY, lw=1)
    for e0, e1 in tx.exons:
        lo, hi = sorted(x([e0, e1]))
        if hi < -w - 5 or lo > w + 5:
            continue
        cds_lo, cds_hi = sorted([tx.tx_pos[tx.cds0], tx.tx_pos[tx.cds1]])
        coding = not (e1 < cds_lo or e0 > cds_hi)
        h = 0.5 if coding else 0.25
        a.add_patch(plt.Rectangle((lo - 0.5, -h), hi - lo + 1, 2 * h, color=INK2, lw=0))
    a.axvline(0, color=ORANGE, lw=1.2)
    a.set_ylim(-0.8, 0.8)
    a.set_yticks([])
    a.grid(False)
    a.spines["left"].set_visible(False)
    a.set_title(f"{cid} · {title}", loc="left")
    a.text(1.0, 1.02, "exon = box, intron = line", transform=a.transAxes, ha="right", fontsize=7.5, color=INK2)

    # B: labelled training variants of this model
    b = axs[1]
    t = train[(train.gene == gene) & (train.pos.between(center - w, center + w))]
    for lab, mk, fc, yy in [(1, "o", INK, 1), (0, "o", "white", 0)]:
        tt = t[t.label == lab]
        b.scatter(x(tt.pos), np.full(len(tt), yy) + np.random.default_rng(0).uniform(-0.15, 0.15, len(tt)),
                  s=16, marker=mk, facecolor=fc, edgecolor=INK, lw=0.8)
    b.set_yticks([0, 1], ["benign", "pathogenic"])
    b.set_ylim(-0.5, 1.5)
    b.set_ylabel("training\nlabels", rotation=0, ha="right", va="center")
    b.grid(axis="y", visible=False)

    def track(ax, col, ylab, thr, lo=None, hi=None):
        for grp, color in CLASS_COLOR.items():
            g = snv[snv.group == grp]
            ax.scatter(x(g.pos), g[col], s=9, color=color, lw=0, alpha=0.85, label=grp)
        cv = snv[snv.vcf == vcf]
        ax.scatter(x(cv.pos), cv[col], s=70, facecolor="none", edgecolor=INK, lw=1.4, zorder=5)
        if thr is not None:
            ax.axhline(thr, color=GREY, lw=0.8, ls=(0, (2, 2)))
        ax.set_ylabel(ylab, rotation=0, ha="right", va="center")
        if lo is not None:
            ax.set_ylim(lo, hi)

    track(axs[2], "model", "model\np(pathogenic)", 0.5, -0.03, 1.03)
    axs[2].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7.5, markerscale=1.6, handletextpad=0.2)
    snv["cadd"] = snv.vcf.map(cadd)
    track(axs[3], "cadd", "CADD v1.7\nphred", 20)
    if has_sge:
        snv["sge"] = snv.vcf.map(dict(zip(sge.vcf, sge.sge_score)))
        track(axs[4], "sge", "SGE function\nscore", None)
        axs[4].axhline(-0.748, color=GREY, lw=0.8, ls=(0, (2, 2)))
        axs[4].axhline(-1.328, color=GREY, lw=0.8, ls=(0, (2, 2)))
        axs[4].text(1.0, -1.45, "LOF below", transform=axs[4].get_yaxis_transform(), fontsize=7, color=INK2, va="top")
    axs[-1].set_xlabel("position relative to the case variant (bp, transcript 5'→3')")
    axs[-1].set_xlim(-w - 2, w + 2)
    fig.savefig(os.path.join(out, f"case_{cid}.png"))
    plt.close(fig)


def summarize(case, snv):
    cid, *_ = case
    r = {"case": cid}
    for grp in CLASS_COLOR:
        g = snv[snv.group == grp]
        r[f"model_{grp}"] = g.model.mean()
        r[f"cadd_{grp}"] = g.cadd.mean()
        r[f"n_{grp}"] = len(g)
    # how much the model score depends on allele vs position in this window
    r["model_between_site_var_share"] = between_share(snv, "model")
    r["cadd_between_site_var_share"] = between_share(snv, "cadd")
    r["case_model"] = snv.loc[snv.vcf == case[3], "model"].iloc[0]
    return r


def between_share(d, col):
    d = d[d[col].notna()]
    site_mean = d.groupby("pos")[col].transform("mean")
    tot = ((d[col] - d[col].mean()) ** 2).sum()
    return float(((site_mean - d[col].mean()) ** 2).sum() / tot)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--window", type=int, default=75)
    ap.add_argument("--run", default="split_position",
                    help="model replacing the position-grouped model (e.g. split_position_multigene); the "
                         "training labels shown are those of the BRCA position split, identical in both")
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    os.makedirs(args.out, exist_ok=True)
    refs = load_references(os.path.join(glm, "data", "reference"))
    txs = {g: Transcript(load_transcript(g, os.path.join(glm, "data", "reference")), *refs[g]) for g in refs}
    cadd_df = pd.read_csv(os.path.join(glm, "data", "scores", "CADD_v1.7_GRCh38_BRCA_SNVs.tsv"), sep="\t", dtype={"chrom": str})
    cadd = dict(zip(cadd_df.chrom + "-" + cadd_df.pos.astype(str) + "-" + cadd_df.ref + "-" + cadd_df.alt, cadd_df.cadd_phred))
    sge = pd.read_csv(os.path.join(glm, "data", "sge_findlay2018.csv"))

    models, rows, all_snv = {}, [], []
    for case in CASES:
        cid, _, gene, vcf, run, split_dir, _ = case
        if run == "split_position" and args.run != run:
            run = args.run  # titles describe the BRCA-only outcome: keep only the variant name
            case = (cid, case[1].split(":")[0] + f" ({run} model)", gene, vcf, run, split_dir, case[6])
        if run not in models:
            models[run] = load_model(os.path.join(glm, "runs", run), "zhihan1996/DNABERT-2-117M",
                                     "7bce263b15377fc15361f52cfab88f8b586abda0", "cuda")
        tx = txs[gene]
        snv = window_snvs(tx, gene, int(vcf.split("-")[1]), args.window)
        snv["model"] = predict(*models[run], snv.sequence.values, "cuda")
        snv["cadd"] = snv.vcf.map(cadd)
        snv["case"] = cid
        plot_case(case, tx, snv, training_variants(glm, split_dir), cadd, sge if gene == "BRCA1" else None, args.out)
        rows.append(summarize(case, snv))
        all_snv.append(snv.drop(columns="sequence"))
        print("done", cid)
    pd.concat(all_snv).to_csv(os.path.join(args.out, "case_snvs.csv"), index=False)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(args.out, "case_summary.csv"), index=False)
    print(s.round(3).T.to_string())

    # global test on all SGE SNVs with the leakage-controlled model
    tx = txs["BRCA1"]
    sge = sge[sge.label.isin([0, 1]) | sge.sge_class.eq("INT")].copy()
    sge["pos"] = sge.vcf.str.split("-").str[1].astype(int)
    sge["consequence"] = [tx.annotate(p, v.split("-")[3])[0] for p, v in zip(sge.pos, sge.vcf)]
    sge["group"] = sge.consequence.map(GROUP)
    sge["model"] = predict(*models[args.run], sge.sequence.values, "cuda")
    sge["cadd"] = sge.vcf.map(cadd)
    sge["neg_sge"] = -sge.sge_score
    g = {c: between_share(sge, c) for c in ["model", "cadd", "neg_sge"]}
    print("\nSGE: share of variance explained by position (between-site):", {k: round(v, 3) for k, v in g.items()})
    print(sge.groupby("group")[["model", "cadd", "sge_score"]].mean().round(3))
    sge.drop(columns="sequence").to_csv(os.path.join(args.out, "sge_position_model.csv"), index=False)
    plot_global(sge, g, args.out, "multi-gene" if "multigene" in args.run else "position split")


def plot_global(sge, shares, out, model_label="position split"):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw={"width_ratios": [1, 1.5], "wspace": 0.55})
    names = {"model": f"DNABERT-2\n({model_label})", "cadd": "CADD v1.7", "neg_sge": "SGE assay\n(ground truth)"}
    y = np.arange(3)[::-1]
    vals = [shares[k] for k in names]
    a1.barh(y, vals, height=0.55, color=[BLUE, GREY, INK2])
    for yi, v in zip(y, vals):
        a1.text(v + 0.02, yi, f"{v:.0%}", va="center", fontsize=8.5)
    a1.set_yticks(y, names.values())
    a1.set_xlim(0, 1.15)
    a1.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    a1.set_xlabel("variance explained by position\n(rest = which allele at that position)")
    a1.set_title("Position vs allele")
    a1.grid(axis="y", visible=False)

    order = ["no protein change", "missense", "loss-of-function"]
    for i, (col, lab) in enumerate([("model", "DNABERT-2 p(pathogenic)"), ("sge_score", "SGE function score")]):
        pass
    data = [sge.loc[sge.group == g, "model"].values for g in order]
    parts = a2.violinplot(data, positions=range(3), widths=0.75, showextrema=False)
    for p, g in zip(parts["bodies"], order):
        p.set_facecolor(CLASS_COLOR[g]); p.set_alpha(0.55); p.set_edgecolor("none")
    for i, d in enumerate(data):
        a2.plot([i - 0.2, i + 0.2], [np.median(d)] * 2, color=INK, lw=1.5)
        a2.text(i, 1.04, f"n={len(d)}", ha="center", fontsize=7.5, color=INK2)
    a2.set_xticks(range(3), ["synonymous /\nintronic / UTR", "missense", "nonsense /\n±1-2 splice"])
    a2.set_ylim(-0.03, 1.1)
    a2.set_ylabel("model p(pathogenic)")
    a2.set_title("Model score by variant class, BRCA1 SGE exons")
    a2.grid(axis="x", visible=False)
    fig.savefig(os.path.join(out, "case_global_sge.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()
