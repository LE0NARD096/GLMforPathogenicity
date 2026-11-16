# Revision results (2026-11-12)

All numbers: accuracy [bootstrap 95% CI], from `evaluate.py`. Full outputs in `GLM/results/`.
Hyperparameters identical to `launcher_GPU_finetune.sh` (lr 1e-5, 5 epochs, seed 42), 500bp sequences.

## Step 1 – leakage-controlled splits (DNABERT-2)
| Split | All test | Variants only | Hard (missense, splice-region, in-frame, start-lost) | AUC |
|---|---|---|---|---|
| Random 70/15/15 (paper, reproduced) | 0.928 [0.916–0.941] | 0.921 | 0.909 | 0.982 |
| Position-grouped (no same-site variant, no shared WT window) | 0.841 [0.823–0.858] | 0.823 | 0.759 | 0.928 |
| 5 kb region-blocked (no test sequence overlaps train) | 0.603 [0.581–0.626] | 0.527 | 0.421 | 0.670 |

Region-blocked: dev loss rises from step 600 while train loss keeps falling → the model memorises
regions; on unseen regions it misses frameshifts (0.38) and nonsense (0.29).

## Step 2 – baselines (accuracy, test set)
| Split | Consequence rule | k-mer LR | Annotation GBM | DNABERT-2 |
|---|---|---|---|---|
| Random | 0.977 | 0.728 | 0.990 | 0.928 |
| Position | 0.977 | 0.722 | 0.983 | 0.841 |
| Block 5 kb | 0.959 | 0.543 | 0.962 | 0.603 |

## Step 3 – tools on the same variants (random-split test set)
| Subset | DNABERT-2 | NT-v2-100M | CADD ≥20 | REVEL ≥0.5 | AlphaMissense ≥0.564 |
|---|---|---|---|---|---|
| All (1801) | 0.928 | 0.907 [0.893–0.920] | – | – | – |
| SNVs (888) | 0.895 | 0.886 | 0.981 | – | – |
| Missense (93) | 0.925 | 0.806 | 0.892 | 0.774 | 0.925 |

## Step 4 – ablation without synthetic wild-type windows (DNABERT-2, random split)
All 0.697, variants 0.684, synonymous 0.076, WT windows 0.799. Training loss stays at 0.53 after 5
epochs: without WT windows the model does not learn the task at these hyperparameters.

## Step 5 – external validation (never in the dataset)
| Set | DNABERT-2 acc / AUC | NT-v2 acc / AUC | CADD AUC | AlphaMissense AUC (missense) |
|---|---|---|---|---|
| Temporal, all (386) | 0.782 / 0.861 | 0.772 / 0.850 | 0.956 (SNVs) | 0.951 |
| former VUS (218) | 0.711 / 0.766 | 0.674 / 0.725 | | |
| new submissions (168) | 0.875 | 0.899 / 0.953 | | |
| BRCA1 SGE, Findlay 2018 (3107 SNVs) | 0.505 / 0.604 | 0.476 / 0.602 | 0.849 | 0.879 |

## Step 6 – error analysis
Subgroup tables (`*_subgroups.csv`): errors concentrate on canonical splice sites, synonymous,
missense and "Likely" labels; predictions with p>0.9 or <0.1 are 0.956 accurate vs 0.619 otherwise.

## Step 7 – multi-gene training (HBOC panel, position-grouped split)
`build_multigene_dataset.py` + `run_experiments.sh multigene`: BRCA1/2 + ATM, BARD1, BRIP1, CDH1, CHEK2,
NF1, PALB2, PTEN, RAD51C, RAD51D, STK11, TP53 (ClinVar 2024-12, ≥2 stars, 500bp, same WT protocol).
Train 18,732 / dev 4,028 / test 4,035; BRCA test set identical to `split_position`.

| Test set | BRCA-only model | Multi-gene model |
|---|---|---|
| BRCA1/2, all (1800) | 0.841 / AUC 0.928 | **0.873 / AUC 0.952** |
| BRCA1/2, variants (1541) | 0.823 / 0.915 | **0.869 / 0.953** (McNemar p=1.6e-6) |
| New genes, variants (2198) | – | 0.779 / 0.829 (nearest-label copy 0.629) |
| Temporal (386) | 0.731 / 0.827 | 0.764 / 0.844 |
| BRCA1 SGE, unseen non-INT SNVs (3198), AUC | 0.611 | 0.654 |
| SGE splice_site / splice_region AUC | 0.409 / 0.608 | 0.621 / 0.693 |
| SGE missense AUC (1732) | 0.596 | 0.562 |

BRCA gains by class (`multigene_vs_brcaonly_by_consequence.csv`): splice_region +0.13, splice_site +0.09,
frameshift +0.07, synonymous +0.05, missense +0.04, nonsense +0.03; WT windows −0.05.
Gain over nearest-label copy grows with gene annotation (RAD51D +0.02, PTEN +0.02 … BRCA2 +0.28).
The consequence rule still beats the model in every gene. Distance-to-nearest-training-variant
stratification is uninformative: >95% of test variants are ≤50 bp from a training variant and the
sparse remainder is deep-intronic benign (`multigene_by_distance.csv`).
Case studies (`case_studies.py --run split_position_multigene`): C1 splice acceptor 0.007 → 0.69 (but
via a regional rise, no splice-specific peak); R3 synonymous 0.50 → 0.29 with stop-gains now separated;
R2 Ser1655Pro 0.87 → 0.03. SGE class means LOF/missense/no-change 0.80/0.74/0.56 → 0.86/0.58/0.46;
between-site variance share 96% → 93%.
