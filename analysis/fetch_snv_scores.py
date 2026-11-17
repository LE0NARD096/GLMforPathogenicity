"""
Precomputed SNV scores for any set of variants (remote tabix, only the blocks containing them):
  GPN-MSA (Benegas et al. 2023/2025, "DNA language models are powerful predictors of genome-wide variant
           effects"): https://huggingface.co/datasets/songlab/gpn-msa-hg38-scores (lower = more deleterious)
  CADD v1.7 PHRED, for genes beyond BRCA1/2

Usage: python fetch_snv_scores.py --csv <annotated predictions>... --out ../../data/scores/snv_scores_extra.tsv
"""
import argparse

import pandas as pd
import pysam

SOURCES = {
    "gpn_msa": ("https://huggingface.co/datasets/songlab/gpn-msa-hg38-scores/resolve/main/scores.tsv.bgz", 4),
    "cadd_phred": ("https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz", 5),
}


def blocks(pos, gap=5000):
    pos = sorted(pos)
    start = prev = pos[0]
    for p in pos[1:]:
        if p - prev > gap:
            yield start, prev
            start = p
        prev = p
    yield start, prev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    vcf = pd.concat([pd.read_csv(f, usecols=["vcf"], low_memory=False) for f in args.csv]).vcf.dropna()
    v = vcf[vcf.str.fullmatch(r"\w+-\d+-[ACGT]-[ACGT]")].drop_duplicates()
    want = set(v)
    parts = v.str.split("-", expand=True)
    out = {k: {} for k in SOURCES}
    for name, (url, col) in SOURCES.items():
        tbx = pysam.TabixFile(url, index=url + ".tbi")
        for chrom, g in parts.groupby(0):
            for s, e in blocks(g[1].astype(int)):
                for line in tbx.fetch(chrom, s - 1, e):
                    f = line.split("\t")
                    key = f"{f[0]}-{f[1]}-{f[2]}-{f[3]}"
                    if key in want:
                        out[name][key] = float(f[col])
        print(f"{name}: {len(out[name])}/{len(want)} SNVs")
    pd.DataFrame({"vcf": sorted(want)}).assign(**{k: lambda d, k=k: d.vcf.map(out[k]) for k in SOURCES}) \
        .to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
