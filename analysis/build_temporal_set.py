"""
Step 5 of the revision: temporal (prospective-like) validation set.

Variants whose classification became available AFTER the dataset was built (ClinVar 2024-12):
  former_VUS : Uncertain significance / Conflicting in 2024-12, now (Likely) Benign or
               (Likely) Pathogenic with >= 2 stars  -> the deployment scenario of the paper
  new        : not in ClinVar 2024-12, now (Likely) Benign/Pathogenic with >= 2 stars
Sequences are built exactly like the training data (SCRIPT/extract_sequences.sh) and any
sequence present in the training dataset is removed.

Usage: python analysis/build_temporal_set.py --ref_dir data/reference \
         --old data/clinvar/variant_summary_2024-12_BRCA_GRCh38.tsv \
         --new data/clinvar/variant_summary_current_BRCA_GRCh38.tsv \
         --dataset_dir data/hf_glm_for_BRCA --out data/temporal_validation.csv
"""
import argparse
import os

import pandas as pd

from annotate_dataset import (STARS, build_sequence, canonical_spdi, consequence_from_hgvs,
                              load_references, CHROM_ACC)

BP = r"(Likely )?([Bb]enign|[Pp]athogenic)|Benign/Likely benign|Pathogenic/Likely pathogenic"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref_dir", required=True)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--dataset_dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    refs = load_references(args.ref_dir)
    old = pd.read_csv(args.old, sep="\t", dtype=str)
    new = pd.read_csv(args.new, sep="\t", dtype=str)
    new = new[new.ClinicalSignificance.str.fullmatch(BP, na=False)
              & (new.ReviewStatus.map(STARS).fillna(0) >= 2)
              & new.PositionVCF.notna() & (new.ReferenceAlleleVCF != "na")]
    old_sig = old.set_index("VariationID").ClinicalSignificance
    is_old_vus = new.VariationID.map(old_sig).str.contains("Uncertain|onflicting", na=False)
    is_new = ~new.VariationID.isin(old.VariationID)
    new = new[is_old_vus | is_new].assign(cohort=lambda d: d.VariationID.map(
        lambda v: "new" if v not in set(old.VariationID) else "former_VUS"))

    train_seqs = set()
    for s in ["train", "dev", "test"]:
        train_seqs |= set(pd.read_csv(os.path.join(args.dataset_dir, f"{s}.csv")).sequence.str.upper())

    rows = []
    for r in new.itertuples(index=False):
        ref, off = refs[r.GeneSymbol]
        spdi = canonical_spdi(ref, off, int(r.PositionVCF) - 1, r.ReferenceAlleleVCF, r.AlternateAlleleVCF)
        seq = build_sequence(ref, off, *spdi) if spdi else None
        if seq is None or seq in train_seqs:
            continue
        rows.append({
            "sequence": seq, "label": int("athogenic" in r.ClinicalSignificance),
            "cohort": r.cohort, "accession": f"VCV{int(r.VariationID):09d}", "gene": r.GeneSymbol,
            "spdi": f"{CHROM_ACC[r.GeneSymbol]}:{spdi[0]}:{spdi[1]}:{spdi[2]}",
            "vcf": f"{r.Chromosome}-{r.PositionVCF}-{r.ReferenceAlleleVCF}-{r.AlternateAlleleVCF}",
            "variant_type": r.Type, "hgvs": r.Name, "consequence": consequence_from_hgvs(r.Name),
            "clnsig_2024-12": old_sig.get(r.VariationID), "clnsig_now": r.ClinicalSignificance,
            "review_now": r.ReviewStatus, "last_evaluated_now": r.LastEvaluated,
        })
    out = pd.DataFrame(rows).drop_duplicates("sequence")
    out.to_csv(args.out, index=False)
    print(out.groupby(["cohort", "label"]).size().unstack(fill_value=0))
    print(pd.crosstab(out.consequence, out.label))


if __name__ == "__main__":
    main()
