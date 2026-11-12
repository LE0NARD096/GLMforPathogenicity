"""
Leakage-controlled train/dev/test splits for the 500bp BRCATOT dataset (revision, Reviewer 1 #2).

Every sequence gets a genomic interval from the Step 0 annotation
(analysis/annotate_dataset.py). Two strategies:

  position : variants are grouped by their (SPDI) genomic position, so all alleles of the
             same site fall in the same split; wild-type windows are grouped in 2 kb blocks.
  block    : everything is grouped in genomic blocks of --block_size bp (default 5 kb), so
             whole regions are held out.

Groups are randomly assigned to train/dev/test until ~70/15/15 of the sequences is reached.
Afterwards a purge removes from train (and dev) every sequence whose 500bp window overlaps
any test window by more than --max_overlap bp (position: only WT windows are purged,
block: all sequences), so the test set has no near-copies in training.

Also writes the variant-only and no-WT variants used by the ablations.
"""
import argparse
import os

import numpy as np
import pandas as pd

L = 500


def assign_groups(df, mode, block_size):
    gene_off = df.gene.map({"BRCA1": 0, "BRCA2": 10**9})
    if mode == "position":
        var = df.kind == "variant"
        g = np.where(var, "v" + (gene_off + df.variant_pos).astype("Int64").astype(str),
                     "w" + (gene_off + df.center // 2000).astype("Int64").astype(str))
    else:
        g = "b" + (gene_off + df.center // block_size).astype("Int64").astype(str)
    return pd.Series(g, index=df.index)


def split_groups(df, groups, seed, frac=(0.70, 0.15, 0.15)):
    rng = np.random.default_rng(seed)
    sizes = groups.value_counts()
    order = rng.permutation(sizes.index.values)
    target_test, target_dev = frac[2] * len(df), frac[1] * len(df)
    split, n_test, n_dev = {}, 0, 0
    for gname in order:
        if n_test < target_test:
            split[gname] = "test"; n_test += sizes[gname]
        elif n_dev < target_dev:
            split[gname] = "dev"; n_dev += sizes[gname]
        else:
            split[gname] = "train"
    return groups.map(split)


def purge(df, split, mode, max_overlap):
    keep = pd.Series(True, index=df.index)
    for gene in df.gene.unique():
        is_test = (split == "test") & (df.gene == gene)
        cand = (split != "test") & (df.gene == gene)
        if mode == "position":  # only WT windows are near-copies of each other
            is_test &= df.kind == "WT"
            cand &= df.kind == "WT"
        test_starts = np.sort(df.start[is_test].values)
        for i in df.index[cand]:
            s = df.start[i]
            j = np.searchsorted(test_starts, s)
            near = test_starts[max(0, j - 1):j + 1]
            if len(near) and (L - np.abs(near - s)).max() > max_overlap:
                keep[i] = False
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--out_root", required=True)
    ap.add_argument("--mode", choices=["position", "block"], required=True)
    ap.add_argument("--block_size", type=int, default=5000)
    ap.add_argument("--max_overlap", type=int, default=0)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    seqs = pd.concat([pd.read_csv(os.path.join(args.data_dir, f"{s}.csv")).assign(split=s, idx=lambda d: d.index)
                      for s in ["train", "dev", "test"]], ignore_index=True)
    ann = pd.read_csv(args.annotation, low_memory=False)
    df = seqs.merge(ann.drop(columns="label"), on=["split", "idx"], how="left", validate="1:1")
    df = df.rename(columns={"split": "orig_split"})
    df = df[df.kind != "unmatched"].reset_index(drop=True)  # 4 sequences without a genomic position

    # 0-based start of the 500bp window on the genome
    df["start"] = np.where(df.kind == "WT", df.window_start - 1,
                           df.variant_pos - 1 - (L - df.spdi.str.split(":").str[3].str.len()) // 2)
    df["center"] = df.start + L // 2

    groups = assign_groups(df, args.mode, args.block_size)
    split = split_groups(df, groups, args.seed)
    keep = purge(df, split, args.mode, args.max_overlap)
    df["split"] = split
    df = df[keep]

    name = f"{args.mode}" + (f"{args.block_size // 1000}kb" if args.mode == "block" else "")
    out = os.path.join(args.out_root, f"split_{name}")
    os.makedirs(out, exist_ok=True)
    for s in ["train", "dev", "test"]:
        df[df.split == s][["sequence", "label"]].to_csv(os.path.join(out, f"{s}.csv"), index=False)
    df[["split", "orig_split", "idx", "kind", "gene", "accession", "start"]].to_csv(
        os.path.join(out, "split_manifest.csv"), index=False)

    print(f"== {name}: purged {int((~keep).sum())} sequences")
    print(df.groupby(["split", "kind", "label"]).size().unstack(fill_value=0))
    # residual leakage check: max overlap of each test window with any train window
    tr = df[df.split == "train"]
    ov = []
    for _, r in df[df.split == "test"].iterrows():
        st = tr.start[tr.gene == r.gene].values
        ov.append(max(0, (L - np.abs(st - r.start)).max()))
    ov = np.array(ov)
    print(f"test windows overlapping a train window by >=450bp: {100 * (ov >= 450).mean():.1f}%  "
          f"(random split: 92.0%), median max overlap {np.median(ov):.0f}bp")


if __name__ == "__main__":
    main()
