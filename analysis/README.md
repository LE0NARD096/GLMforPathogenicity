# Revision analyses

Scripts added for the major revision (TCBB). Paths assume the layout
`GLM/{.venv, data, runs, results, GLMforPathogenicity}`; run them from `GLMforPathogenicity/analysis`
or pass absolute paths.

| Step | Script | What it does | Reviewer |
|---|---|---|---|
| 0 | `annotate_dataset.py` | Maps every sequence of the HF dataset (`leonmas/glm_for_BRCA`, BRCATOT 500bp) to GRCh38 and to its ClinVar record (rebuilds sequences exactly as `SCRIPT/extract_sequences.sh`) | all |
| 1 | `make_splits.py` | Leakage-controlled splits: `position` (same-site variants together, no overlapping WT windows across splits) and `block` (5 kb genomic blocks + purge) | R1 #2 |
| 1 | `run_experiments.sh` | Fine-tuning runs with the hyperparameters of `launcher_GPU_finetune.sh` | R1 #2, R2, R3 |
| 2 | `baselines.py` | Consequence rule, k-mer logistic regression, gradient boosting on annotation features | R2 M4, R3 |
| 3 | `fetch_scores.py` | CADD v1.7 (remote tabix), REVEL and AlphaMissense (MyVariant.info / dbNSFP) | R1 #1, R3 |
| 4 | `run_experiments.sh noWT` | Ablation without synthetic wild-type windows | R2 M2-M3 |
| 5 | `build_temporal_set.py` | Variants classified after the dataset (former VUS + new, ClinVar 2024-12 → current) | R2 #1-2, R3 |
| 5 | `build_sge_set.py` | BRCA1 saturation genome editing (Findlay 2018, MaveDB `urn:mavedb:00000097-0-2`) | R1 #3 |
| 3, 6 | `evaluate.py` | Metrics with bootstrap 95% CI, subgroup error analysis, comparison with tools on the same variants | R2 #5-6, R3 |
| – | `figures.py` | Rebuttal figures (evaluation ladder, rule comparison, confidence triage, coverage, SGE) | all |
| 7 | `build_multigene_dataset.py`, `compare_multigene.py` | Multi-gene (HBOC panel) dataset, position-grouped split; BRCA-only vs multi-gene on the identical BRCA test set | R1 #2, R2 |
| R | `fetch_snv_scores.py`, `rebuttal_numbers.py` | GPN-MSA + CADD for any SNV set; numbers quoted in the rebuttal (tools on identical variants, expert-panel subset, benign vs WT, calibration) | R1 #1, #3; R2 |
| – | `case_studies.py` | In-silico saturation mutagenesis around selected variants vs training labels, CADD, SGE; position-vs-allele variance test | R1 #3, R2 |
| – | `case_highlight.py` | Highlight case for the rebuttal (BRCA1 c.5333-6T>G vs benign c.5333-11G>A): original and multi-gene model vs CADD and GPN-MSA, ±40 bp mutagenesis | R2 #1–2 |
| – | `temporal_overlap.py` | Post-release set: same-position overlap with training variants, accuracy by distance, nearest-label copy and consequence rule per cohort and class | R2 #1–2 |
| – | `export_temporal_table.py` | Supplementary Table S1: every post-release variant with ClinVar classification then and now, both models' scores and calls, and CADD/GPN-MSA/REVEL/AlphaMissense | R2 #1–2, R3 #5 |
| – | `export_variant_review.py` | Review workbook (not in the letter): post-2024-12 variants scored by the multi-gene model; model right where tools miss, every model error with data-driven contributing factors | – |
| – | `predict.py` | Inference with a fine-tuned model on any CSV of 500bp sequences | – |
| – | `common.py` | Shared loaders, metrics, bootstrap | – |

## Data sources
- Dataset: https://huggingface.co/datasets/leonmas/glm_for_BRCA (rev `4cabfd57`)
- Reference: NCBI efetch, `NC_000017.11:43040000-43130000`, `NC_000013.11:32310000-32405000` (GRCh38.p14)
- ClinVar: `variant_summary_2024-12.txt.gz` (archive) and current `variant_summary.txt.gz`, filtered to BRCA1/2 GRCh38
- DNABERT-2: `zhihan1996/DNABERT-2-117M` rev `7bce263b`; Nucleotide Transformer: `InstaDeepAI/nucleotide-transformer-v2-100m-multi-species` rev `f34324c6`

## Typical sequence
```bash
python annotate_dataset.py --data_dir ../../data/hf_glm_for_BRCA --ref_dir ../../data/reference \
    --clinvar ../../data/clinvar/variant_summary_2024-12_BRCA_GRCh38.tsv ../../data/clinvar/variant_summary_current_BRCA_GRCh38.tsv \
    --out ../../data/hf_glm_for_BRCA_annotation.csv
python make_splits.py --data_dir ../../data/hf_glm_for_BRCA --annotation ../../data/hf_glm_for_BRCA_annotation.csv --out_root ../../data --mode position
bash run_experiments.sh ~/GLM repro position block noWT nt_random
python evaluate.py --run_dir ../../runs/split_position --data_dir ../../data/split_position \
    --annotation ../../data/hf_glm_for_BRCA_annotation.csv --scores ../../data/scores
```
