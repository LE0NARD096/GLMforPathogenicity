#!/bin/bash
# Revision experiments: same hyperparameters as launcher_GPU_finetune.sh (500bp, lr 1e-5, 5 epochs)
# Usage: bash analysis/run_experiments.sh <GLM root, e.g. ~/GLM> <run name>...
#   runs: repro | position | block | noWT | nt_random
set -u
ROOT=${1:?GLM root}; shift
PY="$ROOT/.venv/bin/python"
TRAIN="$(dirname "$0")/../train.py"
DNABERT2="--model_name_or_path zhihan1996/DNABERT-2-117M --model_revision 7bce263b15377fc15361f52cfab88f8b586abda0"
NT="--model_name_or_path InstaDeepAI/nucleotide-transformer-v2-100m-multi-species --model_revision f34324c6fde36a4f635f0f1f06cac5d25acd6798"

run() {  # name, data dir, model args
    local name=$1 data=$2; shift 2
    echo "[$(date '+%F %T')] start $name"
    "$PY" "$TRAIN" "$@" --data_path "$data" --kmer -1 --model_max_length 512 \
        --per_device_train_batch_size 8 --per_device_eval_batch_size 16 --gradient_accumulation_steps 1 \
        --learning_rate 0.00001 --num_train_epochs 5 --warmup_steps 50 \
        --evaluation_strategy steps --eval_steps ${EVAL_STEPS:-200} --save_steps ${EVAL_STEPS:-200} --logging_steps ${EVAL_STEPS:-200} --save_total_limit 2 \
        --output_dir "$ROOT/runs/$name" --run_name "$name" --overwrite_output_dir True \
        --find_unused_parameters False --save_model True --seed 42 --report_to none \
        > "$ROOT/runs/$name.log" 2>&1
    echo "[$(date '+%F %T')] end $name (exit $?)"
}

for r in "$@"; do
    case $r in
        repro)     run repro_BRCATOT_500bp "$ROOT/data/hf_glm_for_BRCA" $DNABERT2 ;;
        position)  run split_position      "$ROOT/data/split_position" $DNABERT2 ;;
        block)     run split_block5kb      "$ROOT/data/split_block5kb" $DNABERT2 ;;
        noWT)      run ablation_noWT       "$ROOT/data/split_noWT"     $DNABERT2 ;;
        nt_random) run nt_v2_100m_random   "$ROOT/data/hf_glm_for_BRCA" $NT ;;
        # 2.2x more training data: evaluate/save every 400 steps (~ same number of evaluations per epoch)
        multigene) EVAL_STEPS=400 run split_position_multigene "$ROOT/data/split_position_multigene" $DNABERT2 ;;
        *) echo "unknown run $r" ;;
    esac
done
