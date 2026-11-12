"""
Step 5b of the revision (Reviewer 1 #3): external validation on BRCA1 saturation genome editing
(Findlay et al., Nature 2018; MaveDB urn:mavedb:00000097-0-2, normalized function scores).

Labels follow the thresholds of the paper: FUNC (score > -0.748) -> 0, LOF (score < -1.328) -> 1,
intermediate excluded. HGVS (NM_007294.3) is converted to GRCh38 with the exon structure of the
MANE transcript from Ensembl (NM_007294.4, identical coding sequence; every reference allele is
checked against GRCh38) and the 500bp sequences are built exactly as the training data.

Usage: python analysis/build_sge_set.py --ref_dir data/reference --annotation data/hf_glm_for_BRCA_annotation.csv \
           --out data/sge_findlay2018.csv
"""
import argparse
import io
import re

import pandas as pd
import requests
from Bio.SeqUtils import seq3
from Bio.Seq import Seq

from annotate_dataset import CHROM_ACC, build_sequence, canonical_spdi, consequence_from_hgvs, load_references

MAVEDB = "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000097-0-2/scores"
FUNC, LOF = -0.748, -1.328


ENSEMBL_TX = "https://rest.ensembl.org/lookup/id/ENST00000357654?expand=1;content-type=application/json"
COMP = str.maketrans("ACGT", "TGCA")


def transcript_mapper():
    """c. -> GRCh38 mapper for BRCA1 MANE Select (ENST00000357654 = NM_007294.4, minus strand).
    NM_007294.3 has the same coding sequence, so c. coordinates are identical."""
    tx = requests.get(ENSEMBL_TX, timeout=60).json()
    assert tx["strand"] == -1
    exons = sorted(((e["start"], e["end"]) for e in tx["Exon"]), key=lambda x: -x[1])  # transcript order
    tx_pos = [g for s, e in exons for g in range(e, s - 1, -1)]  # genomic coordinate of each cDNA base
    cds_start = tx_pos.index(tx["Translation"]["end"])  # first coding base (minus strand)
    cds_end = tx_pos.index(tx["Translation"]["start"])

    def to_vcf(hgvs):
        m = re.fullmatch(r".*:c\.([-*]?)(\d+)([+-]\d+)?([ACGT])>([ACGT])", hgvs)
        if not m:
            return None
        prefix, n, offset, a_ref, a_alt = m.groups()
        n = int(n)
        idx = {"": cds_start + n - 1, "-": cds_start - n, "*": cds_end + n}[prefix]
        g = tx_pos[idx] - (int(offset) if offset else 0)  # +k in the transcript = -k on the genome
        return f"17-{g}-{a_ref.translate(COMP)}-{a_alt.translate(COMP)}"

    def protein_change(hgvs, ref, off):
        """p. change for coding SNVs (c.N with no offset), translating the reference codon."""
        m = re.fullmatch(r".*:c\.(\d+)([ACGT])>([ACGT])", hgvs)
        if not m:
            return None
        n, _, a_alt = int(m.group(1)), m.group(2), m.group(3)
        k, phase = (n - 1) // 3, (n - 1) % 3
        codon = "".join(ref[tx_pos[cds_start + 3 * k + j] - 1 - off].translate(COMP) for j in range(3))
        mut = codon[:phase] + a_alt + codon[phase + 1:]
        aa_ref, aa_alt = (seq3(str(Seq(c).translate())) for c in (codon, mut))
        if aa_ref == aa_alt:
            return f"p.{aa_ref}{k + 1}="
        return f"p.{aa_ref}{k + 1}{'Ter' if aa_alt == 'Ter' else aa_alt}"

    return to_vcf, protein_change


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref_dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    sge = pd.read_csv(io.StringIO(requests.get(MAVEDB, timeout=120).text))
    sge = sge[sge.score.notna()]
    sge["sge_class"] = pd.cut(sge.score, [-99, LOF, FUNC, 99], labels=["LOF", "INT", "FUNC"])
    ref, off = load_references(args.ref_dir)["BRCA1"]
    to_vcf, protein_change = transcript_mapper()
    sge["vcf"] = sge.hgvs_nt.map(to_vcf)
    sge["hgvs_pro"] = sge.hgvs_nt.map(lambda h: protein_change(h, ref, off))

    ann = pd.read_csv(args.annotation, low_memory=False)
    in_dataset = dict(zip(ann.vcf.dropna(), ann.split[ann.vcf.notna()]))

    rows, bad = [], 0
    for r in sge[sge.vcf.notna()].itertuples(index=False):
        _, pos, a_ref, a_alt = r.vcf.split("-")
        if ref[int(pos) - 1 - off] != a_ref:  # transcript version / strand sanity check
            bad += 1
            continue
        spdi = canonical_spdi(ref, off, int(pos) - 1, a_ref, a_alt)
        seq = build_sequence(ref, off, *spdi)
        pro = r.hgvs_pro if isinstance(r.hgvs_pro, str) and "p." in r.hgvs_pro else None
        name = r.hgvs_nt + (f" (p.{pro.split('p.')[1]})" if pro else "")
        rows.append({"sequence": seq, "label": {"LOF": 1, "FUNC": 0}.get(r.sge_class, -1),
                     "sge_class": r.sge_class, "sge_score": r.score, "hgvs": r.hgvs_nt, "hgvs_pro": r.hgvs_pro,
                     "vcf": r.vcf, "spdi": f"{CHROM_ACC['BRCA1']}:{spdi[0]}:{spdi[1]}:{spdi[2]}",
                     "gene": "BRCA1", "variant_type": "single nucleotide variant",
                     "consequence": consequence_from_hgvs(name),
                     "in_training_dataset": in_dataset.get(r.vcf, "no")})
    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)
    print(f"SGE variants: {len(sge)}, recoded: {sge.vcf.notna().sum()}, reference mismatch: {bad}")
    print(pd.crosstab(out.sge_class, out.in_training_dataset != "no", colnames=["in HF dataset"]))
    print(pd.crosstab(out.consequence, out.sge_class))


if __name__ == "__main__":
    main()
