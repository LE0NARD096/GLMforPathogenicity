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
