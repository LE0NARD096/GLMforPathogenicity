"""
Multi-gene extension of the BRCATOT 500bp dataset (breast/ovarian cancer predisposition panel),
built with the original protocol and split position-grouped.

Protocol (as for BRCA1/2 in the paper):
  * ClinVar variant_summary 2024-12, GRCh38, review status >= 2 stars,
    Pathogenic/Likely pathogenic -> 1, Benign/Likely benign -> 0
  * small variants (SNV, deletion, duplication, insertion, indel, microsatellite); canonical SPDI;
    500bp window centred on the variant exactly as SCRIPT/extract_sequences.sh
  * wild-type windows (label 0) tiled evenly over the NCBI gene span, as many as
    max(0, #pathogenic - #benign) per gene (SCRIPT/balanceData.py; BRCA1 used a 100bp step, BRCA2 120bp)

Split: BRCA1/2 sequences keep their assignment from data/split_position (so the BRCA test set is
identical to the BRCA-only model); the new genes are split position-grouped with the same rules
(variants grouped by site, WT windows by 2 kb block, ~70/15/15, WT windows overlapping a test WT
window removed from train/dev).

Usage: python analysis/build_multigene_dataset.py --glm_root ~/GLM \
           --clinvar data/clinvar/variant_summary_2024-12_HBOC_GRCh38.tsv --out data/split_position_multigene
"""
import argparse
import glob
import os
import time

import numpy as np
import pandas as pd
import requests

from annotate_dataset import SEQ_LEN, build_sequence, canonical_spdi, consequence_from_hgvs
from common import load_split
from make_splits import split_groups

GENES = ["ATM", "BARD1", "BRIP1", "CDH1", "CHEK2", "NF1", "PALB2", "PTEN", "RAD51C", "RAD51D", "STK11", "TP53"]
STARS2 = {"criteria provided, multiple submitters, no conflicts", "reviewed by expert panel", "practice guideline"}
PATH = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BEN = {"Benign", "Likely benign", "Benign/Likely benign"}
TYPES = {"single nucleotide variant", "Deletion", "Duplication", "Insertion", "Indel", "Microsatellite"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def gene_span(gene_id):
    r = requests.get(f"{EUTILS}/esummary.fcgi", params={"db": "gene", "id": gene_id, "retmode": "json"}, timeout=60)
    gi = r.json()["result"][str(gene_id)]["genomicinfo"][0]
    s, e = sorted([int(gi["chrstart"]), int(gi["chrstop"])])
    return gi["chraccver"], s + 1, e + 1  # 1-based inclusive


def fetch_reference(ref_dir, gene, acc, start, stop):
    path = os.path.join(ref_dir, f"{gene}_GRCh38_{acc}_{start}-{stop}.fasta")
    if not os.path.exists(path):
        r = requests.get(f"{EUTILS}/efetch.fcgi", params={"db": "nuccore", "id": acc, "seq_start": start,
                                                           "seq_stop": stop, "rettype": "fasta", "retmode": "text"}, timeout=120)
        r.raise_for_status()
        seq = "".join(r.text.splitlines()[1:]).upper()
        assert len(seq) == stop - start + 1, f"{gene}: got {len(seq)} bp"
        with open(path, "w") as f:
            f.write(f">{acc}:{start}-{stop} {gene} GRCh38\n{seq}\n")
        time.sleep(0.5)
    with open(path) as f:
        f.readline()
        return "".join(line.strip() for line in f), start - 1


def build_gene(gene, cv, ref_dir):
    g = cv[cv.GeneSymbol == gene]
    acc, gs, ge = gene_span(g.GeneID.iloc[0])
    lo = min(gs, g.PositionVCF.astype(int).min()) - 1000
    hi = max(ge, g.PositionVCF.astype(int).max()) + 1000
    ref, off = fetch_reference(ref_dir, gene, acc, lo, hi)
    rows = []
    for r in g.itertuples(index=False):
        spdi = canonical_spdi(ref, off, int(r.PositionVCF) - 1, r.ReferenceAlleleVCF, r.AlternateAlleleVCF)
        seq = build_sequence(ref, off, *spdi) if spdi else None
        if seq is None:
            continue
        rows.append({"sequence": seq, "label": r.label, "kind": "variant", "gene": gene,
                     "accession": f"VCV{int(r.VariationID):09d}", "spdi": f"{acc}:{spdi[0]}:{spdi[1]}:{spdi[2]}",
                     "vcf": f"{r.Chromosome}-{r.PositionVCF}-{r.ReferenceAlleleVCF}-{r.AlternateAlleleVCF}",
                     "variant_type": r.Type, "hgvs": r.Name, "consequence": consequence_from_hgvs(r.Name),
                     "clnsig_2024-12": r.ClinicalSignificance, "stars_2024-12": 3 if "expert" in r.ReviewStatus else 2,
                     "variant_pos": spdi[0] + 1, "start": spdi[0] - (SEQ_LEN - len(spdi[2])) // 2})
    v = pd.DataFrame(rows).drop_duplicates("sequence")
    n_wt = max(0, int((v.label == 1).sum() - (v.label == 0).sum()))
    if n_wt:
        starts = np.linspace(gs - 1, ge - SEQ_LEN, n_wt).round().astype(int)  # 0-based window starts in the gene span
        wt = pd.DataFrame({"sequence": [ref[s - off:s - off + SEQ_LEN] for s in starts], "label": 0, "kind": "WT",
                           "gene": gene, "start": starts, "consequence": "wildtype"})
        v = pd.concat([v, wt], ignore_index=True)
    print(f"{gene:7s} span {acc}:{gs}-{ge}  variants {int((v.kind == 'variant').sum()):5d} "
          f"(P {int(((v.kind == 'variant') & (v.label == 1)).sum())}, B {int(((v.kind == 'variant') & (v.label == 0)).sum())})"
          f"  WT {n_wt} (step {((ge - gs - SEQ_LEN) / max(n_wt - 1, 1)):.0f} bp)")
    return v


def purge_wt(df, max_overlap=0):
    keep = pd.Series(True, index=df.index)
    for gene in df.gene.unique():
        wt = (df.gene == gene) & (df.kind == "WT")
        test_starts = np.sort(df.start[wt & (df.split == "test")].values)
        for i in df.index[wt & (df.split != "test")]:
            j = np.searchsorted(test_starts, df.start[i])
            near = test_starts[max(0, j - 1):j + 1]
            if len(near) and (SEQ_LEN - np.abs(near - df.start[i])).max() > max_overlap:
                keep[i] = False
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm_root", required=True)
    ap.add_argument("--clinvar", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    glm = os.path.expanduser(args.glm_root)
    ref_dir = os.path.join(glm, "data", "reference")

    cv = pd.read_csv(args.clinvar, sep="\t", dtype=str, low_memory=False)
    cv = cv[cv.ReviewStatus.isin(STARS2) & cv.Type.isin(TYPES) & cv.PositionVCF.notna()
            & (cv.ReferenceAlleleVCF != "na") & (cv.AlternateAlleleVCF != "na")]
    cv = cv[cv.ClinicalSignificance.isin(PATH | BEN)].drop_duplicates("VariationID").copy()
    cv["label"] = cv.ClinicalSignificance.isin(PATH).astype(int)
    new = pd.concat([build_gene(g, cv, ref_dir) for g in GENES], ignore_index=True)

    # position-grouped split of the new genes (same rules as make_splits.py --mode position)
    off = new.gene.map({g: (i + 3) * 10**9 for i, g in enumerate(GENES)})
    groups = pd.Series(np.where(new.kind == "variant", "v" + (off + new.variant_pos.fillna(0)).astype("int64").astype(str),
                                "w" + (off + (new.start + SEQ_LEN // 2) // 2000).astype("int64").astype(str)), index=new.index)
    new["split"] = split_groups(new, groups, args.seed)
    keep = purge_wt(new)
    new = new[keep]

    # BRCA1/2: identical assignment to the BRCA-only position split
    brca = pd.concat([d.assign(split=s) for s, d in
                      load_split(os.path.join(glm, "data", "split_position"),
                                 os.path.join(glm, "data", "hf_glm_for_BRCA_annotation.csv")).items()], ignore_index=True)
    brca["start"] = np.where(brca.kind == "WT", brca.window_start - 1,
                             brca.variant_pos - 1 - (SEQ_LEN - brca.spdi.str.split(":").str[3].str.len()) // 2)

    cols = ["sequence", "label", "split", "kind", "gene", "accession", "spdi", "vcf", "variant_type", "hgvs",
            "consequence", "clnsig_2024-12", "stars_2024-12", "variant_pos", "start"]
    df = pd.concat([brca[cols], new[cols]], ignore_index=True)
    dup = df.sequence.duplicated(keep="first")
    df = df[~dup]

    os.makedirs(args.out, exist_ok=True)
    for s in ["train", "dev", "test"]:
        d = df[df.split == s]
        d[["sequence", "label"]].to_csv(os.path.join(args.out, f"{s}.csv"), index=False)
        d.drop(columns="sequence").to_csv(os.path.join(args.out, f"{s}_annotation.csv"), index=False)
    print(f"\npurged WT windows: {int((~keep).sum())}, duplicate sequences dropped: {int(dup.sum())}")
    print(df.groupby(["split", "label"]).size().unstack())
    print(df.assign(new_gene=~df.gene.isin(["BRCA1", "BRCA2"])).groupby(["new_gene", "split"]).size().unstack())


if __name__ == "__main__":
    main()
