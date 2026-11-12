"""
Predict pathogenicity for a CSV of 500bp sequences with a model fine-tuned by train.py.

The architecture is rebuilt exactly as in train.py (base model + revision from the Hub) and the
fine-tuned weights are loaded from <model_dir>/model.safetensors (the best checkpoint, saved
by train.py with --save_model True).

Usage: python analysis/predict.py --model_dir runs/repro_BRCATOT_500bp --input seqs.csv --output preds.csv
       [--base zhihan1996/DNABERT-2-117M --revision 7bce263...] [--device cpu|cuda]
Input CSV needs a `sequence` column; other columns are copied to the output.
"""
import argparse
import os

import numpy as np
import pandas as pd
import torch
import transformers
from safetensors.torch import load_file
from transformers.models.bert.configuration_bert import BertConfig


def load_model(model_dir, base, revision, device):
    is_dnabert2 = "DNABERT-2" in base
    config_cls = BertConfig if is_dnabert2 else transformers.AutoConfig
    config = config_cls.from_pretrained(base, revision=revision, num_labels=2, trust_remote_code=True)
    tokenizer = transformers.AutoTokenizer.from_pretrained(base, revision=revision, trust_remote_code=True,
                                                           model_max_length=512, padding_side="right")
    model = transformers.AutoModelForSequenceClassification.from_pretrained(
        base, revision=revision, config=config, trust_remote_code=True)
    model.load_state_dict(load_file(os.path.join(model_dir, "model.safetensors")), strict=True)
    return tokenizer, model.to(device).eval()


@torch.no_grad()
def predict(tokenizer, model, sequences, device, batch_size=32):
    probs = []
    for i in range(0, len(sequences), batch_size):
        enc = tokenizer(list(sequences[i:i + batch_size]), return_tensors="pt", padding="longest",
                        truncation=True, max_length=512)
        logits = model(input_ids=enc["input_ids"].to(device),
                       attention_mask=enc["attention_mask"].to(device)).logits
        probs.append(torch.softmax(logits.float(), dim=-1)[:, 1].cpu().numpy())
    return np.concatenate(probs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model_dir", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--base", default="zhihan1996/DNABERT-2-117M")
    ap.add_argument("--revision", default="7bce263b15377fc15361f52cfab88f8b586abda0")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    args = ap.parse_args()
    df = pd.read_csv(args.input)
    tok, model = load_model(args.model_dir, args.base, args.revision, args.device)
    df["prob_pathogenic"] = predict(tok, model, df.sequence.str.upper().values, args.device)
    df["predicted_class"] = (df.prob_pathogenic > 0.5).astype(int)
    df.to_csv(args.output, index=False)
    print(f"wrote {len(df)} predictions to {args.output}")


if __name__ == "__main__":
    main()
