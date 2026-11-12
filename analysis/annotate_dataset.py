"""
Step 0 of the revision: annotate every sequence of the published dataset
(https://huggingface.co/datasets/leonmas/glm_for_BRCA, BRCATOT 500bp) with its
genomic origin and ClinVar metadata.

How it works
------------
1. Wild-type windows: a sequence that is an exact substring of the GRCh38
   reference is a synthetic wild-type window (label 0, added for balancing).
2. Variant sequences: every BRCA1/BRCA2 ClinVar variant is converted to its
   canonical (fully justified) SPDI and the 500bp mutated sequence is rebuilt
   exactly as in SCRIPT/extract_sequences.sh (variant centred, total length 500).
   Dataset sequences are matched to rebuilt ones by exact string equality.

Usage
-----
python analysis/annotate_dataset.py \
    --data_dir  ~/GLM/data/hf_glm_for_BRCA \
    --ref_dir   ~/GLM/data/reference \
    --clinvar   ~/GLM/data/clinvar/variant_summary_2024-12_BRCA_GRCh38.tsv \
                ~/GLM/data/clinvar/variant_summary_current_BRCA_GRCh38.tsv \
    --out       ~/GLM/data/hf_glm_for_BRCA_annotation.csv

Reference FASTA files are expected as <ref_dir>/<GENE>_GRCh38_<ACCESSION>_<start>-<stop>.fasta
(plus strand, 1-based inclusive coordinates), fetched from NCBI efetch.
"""
import argparse
import glob
import os
import re

import pandas as pd

SEQ_LEN = 500
CHROM_ACC = {"BRCA1": "NC_000017.11", "BRCA2": "NC_000013.11"}

STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, single submitter": 1,
}


# ----------------------------------------------------------------------------- reference
def load_references(ref_dir):
    refs = {}
    for gene in CHROM_ACC:
        path = glob.glob(os.path.join(ref_dir, f"{gene}_GRCh38_*.fasta"))[0]
        with open(path) as f:
            header = f.readline()
            seq = "".join(line.strip() for line in f).upper()
        start1 = int(header.split(":")[1].split("-")[0])  # 1-based start of the fetched region
        refs[gene] = (seq, start1 - 1)  # (sequence, 0-based genomic offset)
    return refs


# ----------------------------------------------------------------------------- SPDI
def canonical_spdi(ref, off, pos0, del_seq, ins_seq):
    """Fully justified (NCBI canonical) SPDI for a variant given as 0-based genomic
    position + deleted/inserted sequence. `ref` is the reference region starting at
    genomic 0-based coordinate `off`. Returns (pos0, deleted, inserted) or None."""
    p = pos0 - off
    if p < 0 or p + len(del_seq) > len(ref):  # outside the fetched reference region
        return None
    # trim common suffix, then prefix -> minimal representation
    while del_seq and ins_seq and del_seq[-1] == ins_seq[-1]:
        del_seq, ins_seq = del_seq[:-1], ins_seq[:-1]
    while del_seq and ins_seq and del_seq[0] == ins_seq[0]:
        del_seq, ins_seq, p = del_seq[1:], ins_seq[1:], p + 1
    if ref[p:p + len(del_seq)] != del_seq:
        return None
    if del_seq and ins_seq:  # substitution / complex: no repeat expansion
        return p + off, del_seq, ins_seq
    if not del_seq and not ins_seq:
        return None
    if del_seq:  # pure deletion
        k = len(del_seq)
        while p > 0 and ref[p - 1] == ref[p + k - 1]:
            p -= 1
        q = p
        while q + k < len(ref) and ref[q + k] == ref[q]:
            q += 1
        return p + off, ref[p:q + k], ref[p + k:q + k]
    # pure insertion of ins_seq before ref[p]
    ins = ins_seq
    while p > 0 and ref[p - 1] == ins[-1]:
        ins = ins[-1] + ins[:-1]
        p -= 1
    q, rot = p, ins
    while q < len(ref) and ref[q] == rot[0]:
        rot = rot[1:] + ref[q]
        q += 1
    return p + off, ref[p:q], ins + ref[p:q]


def build_sequence(ref, off, pos0, del_seq, ins_seq):
    """Rebuild the mutated window exactly as SCRIPT/extract_sequences.sh does."""
    context = SEQ_LEN - len(ins_seq)
    if context < 0:
        return None
    left = context // 2
    right = context - left
    p = pos0 - off
    start = p - left
    end = p + len(del_seq) + right
    if start < 0 or end > len(ref):
        return None
    seq = ref[start:p] + ins_seq + ref[p + len(del_seq):end]
    return seq if len(seq) == SEQ_LEN else None


# ----------------------------------------------------------------------------- annotation
def consequence_from_hgvs(name):
    """Coarse molecular consequence from the ClinVar HGVS name."""
    if not isinstance(name, str):
        return "unknown"
    m = re.search(r"\(p\.([^)]*)\)", name)
    if m:
        p = m.group(1)
        if "fs" in p:
            return "frameshift"
        if p.endswith("=") or p == "=":
            return "synonymous"
        if "Ter" in p and "ext" in p:
            return "stop_lost"
        if p.endswith("Ter") or p.endswith("*"):
            return "nonsense"
        if "Met1" in p and ("?" in p or "Met1" == p[:4]):
            return "start_lost"
        if any(x in p for x in ("del", "ins", "dup")):
            return "inframe_indel"
        if re.fullmatch(r"[A-Z][a-z]{2}\d+[A-Z][a-z]{2}", p):
            return "missense"
        return "protein_other"
    c = re.search(r"c\.([^ (]*)", name)
    if not c:
        return "unknown"
    c = c.group(1)
    if c.startswith("-") or c.startswith("*"):
        return "UTR"
    off = re.search(r"\d+([+-])(\d+)", c)
    if off:
        d = int(off.group(2))
        if d <= 2:
            return "splice_site"
        if d <= 10:
            return "splice_region"
        return "intronic"
    return "coding_other"


def clinvar_index(refs, tsv, tag):
    cv = pd.read_csv(tsv, sep="\t", dtype=str, low_memory=False)
    cv = cv[cv.PositionVCF.notna() & (cv.ReferenceAlleleVCF != "na") & (cv.AlternateAlleleVCF != "na")]
    index = {}
    for r in cv.itertuples(index=False):
        ref, off = refs[r.GeneSymbol]
        spdi = canonical_spdi(ref, off, int(r.PositionVCF) - 1, r.ReferenceAlleleVCF, r.AlternateAlleleVCF)
        if spdi is None:
            continue
        seq = build_sequence(ref, off, *spdi)
        if seq is None:
            continue
        rec = {
            "VariationID": r.VariationID,
            "accession": f"VCV{int(r.VariationID):09d}",
            "spdi": f"{CHROM_ACC[r.GeneSymbol]}:{spdi[0]}:{spdi[1]}:{spdi[2]}",
            "vcf": f"{r.Chromosome}-{r.PositionVCF}-{r.ReferenceAlleleVCF}-{r.AlternateAlleleVCF}",
            "clinvar_gene": r.GeneSymbol,
            "variant_type": r.Type,
            "hgvs": r.Name,
            "consequence": consequence_from_hgvs(r.Name),
            f"clnsig_{tag}": r.ClinicalSignificance,
            f"review_{tag}": r.ReviewStatus,
            f"stars_{tag}": STARS.get(r.ReviewStatus, 0),
            f"n_submitters_{tag}": r.NumberSubmitters,
            f"last_evaluated_{tag}": r.LastEvaluated,
        }
        index.setdefault(seq, {}).setdefault(r.VariationID, rec)
    return index


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True)
    ap.add_argument("--ref_dir", required=True)
    ap.add_argument("--clinvar", nargs="+", required=True,
                    help="filtered variant_summary TSVs; the first is the release closest to the dataset")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    refs = load_references(args.ref_dir)
    tags = [re.search(r"variant_summary_([^_]+)_", os.path.basename(p)).group(1) for p in args.clinvar]
    indexes = [clinvar_index(refs, p, t) for p, t in zip(args.clinvar, tags)]

    rows = []
    for split in ["train", "dev", "test"]:
        df = pd.read_csv(os.path.join(args.data_dir, f"{split}.csv"))
        for i, (s, y) in enumerate(zip(df.sequence.str.upper(), df.label)):
            row = {"split": split, "idx": i, "label": int(y), "kind": "unmatched"}
            for gene, (ref, off) in refs.items():
                p = ref.find(s)
                if p >= 0:
                    row.update(kind="WT", gene=gene, window_start=p + off + 1)
                    break
            else:
                ids = {}
                for ix in indexes:
                    for vid, rec in ix.get(s, {}).items():
                        ids.setdefault(vid, {}).update(rec)
                if ids:
                    recs = list(ids.values())
                    row.update(recs[0])
                    row.update(kind="variant", gene=recs[0]["clinvar_gene"], n_clinvar_matches=len(recs))
                    spdi_pos = int(recs[0]["spdi"].split(":")[1])
                    row["variant_pos"] = spdi_pos + 1
            rows.append(row)

    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)

    print(out.groupby(["kind", "label"]).size().unstack(fill_value=0))
    var = out[out.kind == "variant"]
    first = f"clnsig_{tags[0]}"
    if first in var:
        print(f"\nvariants found in the {tags[0]} release: {var[first].notna().sum()} / {len(var)}")
    print(f"multiple ClinVar records for the same sequence: {(var.n_clinvar_matches > 1).sum()}")


if __name__ == "__main__":
    main()
