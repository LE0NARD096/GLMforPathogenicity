"""
Step 3 of the revision: scores of established variant-effect predictors for every SNV.

  CADD v1.7 (GRCh38)      : remote tabix query on the official whole-genome SNV file
                            (https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/)
  REVEL, AlphaMissense    : dbNSFP fields via MyVariant.info (batch POST, hg38), missense only

Usage: python analysis/fetch_scores.py --vcf_csv data/hf_glm_for_BRCA_annotation.csv data/temporal_validation.csv \
           --out_dir data/scores
"""
import argparse
import os
import time

import pandas as pd
import requests

CADD_URL = "https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"
REGIONS = [("17", 43040000, 43130000), ("13", 32310000, 32405000)]


def fetch_cadd(path):
    if os.path.exists(path):
        return
    import pysam
    tbx = pysam.TabixFile(CADD_URL)
    with open(path, "w") as f:
        f.write("chrom\tpos\tref\talt\tcadd_raw\tcadd_phred\n")
        for c, s, e in REGIONS:
            for line in tbx.fetch(c, s, e):
                f.write(line + "\n")


def first(x):
    return x[0] if isinstance(x, list) else x


def fetch_myvariant(vcfs, path, batch=200, retries=5):
    rows = []
    for i in range(0, len(vcfs), batch):
        chunk = vcfs[i:i + batch]
        ids = ["chr{}:g.{}{}>{}".format(*v.split("-")) for v in chunk]
        for attempt in range(retries):
            r = requests.post("https://myvariant.info/v1/variant",
                              data={"ids": ",".join(ids), "assembly": "hg38",
                                    "fields": "dbnsfp.revel.score,dbnsfp.alphamissense.score,dbnsfp.alphamissense.pred"},
                              timeout=120)
            if r.ok:
                break
            time.sleep(5 * (attempt + 1))
        r.raise_for_status()
        for v, hit in zip(chunk, r.json()):
            db = hit.get("dbnsfp", {}) if isinstance(hit, dict) else {}
            am = db.get("alphamissense", {})
            rev = db.get("revel", {})
            rows.append({"vcf": v,
                         "revel": first(rev.get("score")) if rev else None,
                         "alphamissense": first(am.get("score")) if am else None,
                         "alphamissense_pred": first(am.get("pred")) if am else None})
        time.sleep(1)
    pd.DataFrame(rows).to_csv(path, index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf_csv", nargs="+", required=True, help="CSVs with `vcf` and `variant_type` columns")
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    fetch_cadd(os.path.join(args.out_dir, "CADD_v1.7_GRCh38_BRCA_SNVs.tsv"))
    vcfs = set()
    for p in args.vcf_csv:
        d = pd.read_csv(p, low_memory=False)
        vcfs |= set(d.vcf[d.variant_type == "single nucleotide variant"].dropna())
    fetch_myvariant(sorted(vcfs), os.path.join(args.out_dir, "myvariant_revel_alphamissense.csv"))
    print(f"scores fetched for {len(vcfs)} SNVs")


if __name__ == "__main__":
    main()
