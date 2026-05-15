"""
evaluate_create.py
------------------
Evaluate a CREATE model directory on a test FASTA and report
per-class and hierarchical metrics.

Handles per-model k values (needed for custom model where
ClassI/TE were trained with k=6, others with k=7).

Input FASTA header format: >LeafNodeName#SequenceID
  The leaf node name is used as ground truth.

Usage:
    # Custom model (mixed k values)
    python evaluate_create.py \
        -i  test.fasta \
        -d  /path/to/trained_models \
        -o  results/custom \
        --model-k TE:6 ClassI:6 \
        -l  300

    # Original CREATE model (uniform k=7, l=600)
    python evaluate_create.py \
        -i  test.fasta \
        -d  /path/to/original/model \
        -o  results/original \
        -k  7 \
        -l  600
"""

import os
import sys
import argparse
import numpy as np
import pandas as pd
from collections import defaultdict
from sklearn.metrics import classification_report, precision_recall_fscore_support

os.environ["CUDA_VISIBLE_DEVICES"] = "-1"   # force CPU (change to "0" if GPU available)

import tensorflow as tf
from tensorflow.keras.models import load_model

_SCRIPTS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _SCRIPTS)
from tetree import get_parent_nodes, get_leaf_nodes, find_node_path
from generate_data import get_kmer_data, get_oh_data
from classify_pipeline import get_labels, thred_lcpn, get_res


# ── per-model default parameters ─────────────────────────────────────────────
DEFAULT_K = 7
DEFAULT_L = 600

MODEL_LIST = [n for n in get_parent_nodes() if n not in ("Sub1", "Sub2")]
LEAF_NODES = set(get_leaf_nodes())


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input",    required=True,
                    help="Test FASTA (header: >LeafName#ID)")
    ap.add_argument("-d", "--model-dir", required=True,
                    help="Directory containing trained model subdirs")
    ap.add_argument("-o", "--output-dir", default="./eval_output",
                    help="Directory to save results (default: ./eval_output)")
    ap.add_argument("-k", "--k-mer",    type=int, default=DEFAULT_K,
                    help=f"Default k-mer size for all models (default: {DEFAULT_K})")
    ap.add_argument("-l", "--seq-len",  type=int, default=DEFAULT_L,
                    help=f"Sequence length for RNN input (default: {DEFAULT_L})")
    ap.add_argument("--model-k", nargs="*", default=[],
                    metavar="MODEL:K",
                    help="Per-model k override, e.g. --model-k TE:6 ClassI:6")
    ap.add_argument("-p", "--prob-thr", type=float, default=0.90,
                    help="Probability threshold (default: 0.90)")
    ap.add_argument("--train-reports", default=None,
                    metavar="DIR",
                    help="Directory of pred_reports from training (e.g. output_model/pred_reports). "
                         "When provided, actual label names are read from {MODEL}_prob.txt headers "
                         "instead of get_labels(), handling models trained on a subset of classes.")
    return ap.parse_args()


def parse_model_k(overrides, default_k):
    """Return dict model_name → k."""
    k_map = {m: default_k for m in MODEL_LIST}
    for item in overrides:
        name, val = item.split(":")
        k_map[name] = int(val)
    return k_map


def load_train_labels(train_reports_dir):
    """Read actual label names from training pred_report prob files.

    Returns dict model_name → list[str], only for models whose file exists.
    Column names are read from the first header row (every other column, since
    the prob.txt duplicates true/pred labels: true_col, pred_col, true_col, ...).
    """
    label_map = {}
    if train_reports_dir is None:
        return label_map
    for model_name in MODEL_LIST:
        path = os.path.join(train_reports_dir, f"{model_name}_prob.txt")
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            header = fh.readline().strip().split("\t")
        # header format: [blank, label1, label2, ..., label1, label2, ...]
        # first token is the index column (empty string), then n true-label cols,
        # then n pred-label cols. Take unique labels preserving order.
        cols = [c for c in header if c]  # drop empty index token
        n = len(cols) // 2
        label_map[model_name] = cols[:n]
    return label_map


def read_fasta(fasta_path):
    """Return list of (leaf_node_name, seq_id, sequence)."""
    records = []
    current_header = None
    current_seq = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if current_header:
                    leaf, seq_id = current_header.split("#", 1)
                    records.append((leaf, seq_id, "".join(current_seq)))
                current_header = line[1:].strip()
                current_seq = []
            else:
                current_seq.append(line.strip())
    if current_header:
        leaf, seq_id = current_header.split("#", 1)
        records.append((leaf, seq_id, "".join(current_seq)))
    return records


def write_temp_fasta(records, path):
    """Write records to a temporary FASTA (needed by get_kmer_data / get_oh_data)."""
    with open(path, "w") as fh:
        for leaf, seq_id, seq in records:
            fh.write(f">{leaf}#{seq_id}\n{seq}\n")


def get_kmer_matrix(fasta_path, k):
    X = get_kmer_data(fasta_path, k)
    X = X.reshape(X.shape[0], 1, pow(4, k), 1).astype("float64")
    return X


def get_oh_matrix(fasta_path, l):
    return get_oh_data(fasta_path, l)


def hierarchical_classify(prob_dir, k_map, prob_thr):
    """Run hierarchical LCPN classification using per-model probability files."""
    res_dict = {}
    for model_name in MODEL_LIST:
        prob_file = os.path.join(prob_dir, f"{model_name}_pred_prob.txt")
        if not os.path.exists(prob_file):
            print(f"  WARNING: missing {prob_file}", file=sys.stderr)
            continue
        df = pd.read_csv(prob_file, sep="\t", index_col=0)
        res_dict[model_name] = df

    leaf_nodes = list(LEAF_NODES)
    n = list(res_dict.values())[0].shape[0]
    pred_labels = []
    for idx in range(n):
        pred = next(thred_lcpn(idx, res_dict, prob_thr, "TE", leaf_nodes))
        pred_labels.append(pred)
    return pred_labels


def compute_metrics(true_labels, pred_labels, output_dir):
    """Save per-class and overall metrics."""
    os.makedirs(output_dir, exist_ok=True)

    # Align label set
    all_labels = sorted(set(true_labels) | set(pred_labels))

    report = classification_report(
        true_labels, pred_labels,
        labels=all_labels,
        zero_division=0,
        digits=4,
        output_dict=True
    )
    df = pd.DataFrame(report).transpose()
    df.to_csv(os.path.join(output_dir, "per_class_metrics.tsv"), sep="\t")

    # Hierarchical metrics
    true_hi = [find_node_path(l).split("@") for l in true_labels]
    pred_hi = [find_node_path(p).split("@") for p in pred_labels]

    from eva_metrics import HierarchicalMetric
    hi = HierarchicalMetric(true_hi, pred_hi)
    hi_metrics = {
        "hierarchical_precision": hi.hierarchical_precision,
        "hierarchical_recall":    hi.hierarchical_recall,
        "hierarchical_f1":        hi.hierarchical_f1,
    }
    pd.Series(hi_metrics).to_csv(
        os.path.join(output_dir, "hierarchical_metrics.tsv"), sep="\t", header=False
    )

    # Print summary
    print(f"\n{'='*55}")
    print(f"  hP = {hi.hierarchical_precision:.4f}")
    print(f"  hR = {hi.hierarchical_recall:.4f}")
    print(f"  hF = {hi.hierarchical_f1:.4f}")
    print(f"{'='*55}")
    print(classification_report(true_labels, pred_labels,
                                 labels=all_labels, zero_division=0, digits=4))

    return df, hi_metrics


def main():
    args = parse_args()
    k_map = parse_model_k(args.model_k, args.k_mer)
    l = args.seq_len
    train_label_map = load_train_labels(args.train_reports)

    os.makedirs(args.output_dir, exist_ok=True)
    prob_dir = os.path.join(args.output_dir, "temp_prob")
    os.makedirs(prob_dir, exist_ok=True)

    # Write temp FASTA (needed by generate_data functions)
    temp_fasta = os.path.join(args.output_dir, "temp_test.fasta")
    print("Reading test FASTA ...", file=sys.stderr)
    records = read_fasta(args.input)
    print(f"  {len(records):,} sequences", file=sys.stderr)
    write_temp_fasta(records, temp_fasta)

    true_labels = [r[0] for r in records]

    # Pre-compute one-hot (same l for all models)
    print(f"\nComputing one-hot encoding (l={l}) ...", file=sys.stderr)
    X_oh = get_oh_matrix(temp_fasta, l)

    # Pre-compute k-mer matrices for each unique k used
    unique_ks = set(k_map.values())
    kmer_cache = {}
    for k in unique_ks:
        print(f"Computing k-mer matrix (k={k}) ...", file=sys.stderr)
        kmer_cache[k] = get_kmer_matrix(temp_fasta, k)

    # Run each model and save probability files
    print("\nRunning model predictions ...", file=sys.stderr)
    for model_name in MODEL_LIST:
        model_path = os.path.join(args.model_dir, model_name)
        if not os.path.exists(model_path):
            print(f"  SKIP {model_name} (not found at {model_path})", file=sys.stderr)
            continue

        k = k_map[model_name]
        X_kmer = kmer_cache[k]
        print(f"  {model_name} (k={k}) ...", file=sys.stderr)

        model = load_model(model_path)
        probs = model.predict([X_kmer, X_oh], verbose=0)
        labels = train_label_map.get(model_name) or get_labels(model_name)
        df = pd.DataFrame(probs, columns=labels)
        df.to_csv(os.path.join(prob_dir, f"{model_name}_pred_prob.txt"), sep="\t")

    # Hierarchical classification
    print("\nRunning hierarchical classification ...", file=sys.stderr)
    pred_labels = hierarchical_classify(prob_dir, k_map, args.prob_thr)

    # Compute and save metrics
    print("\nComputing metrics ...", file=sys.stderr)
    compute_metrics(true_labels, pred_labels, args.output_dir)

    # Save predictions
    pred_df = pd.DataFrame({
        "seq_id":     [r[1] for r in records],
        "true_label": true_labels,
        "pred_label": pred_labels,
    })
    pred_df.to_csv(os.path.join(args.output_dir, "predictions.tsv"), sep="\t", index=False)
    print(f"\nResults saved to: {args.output_dir}", file=sys.stderr)


if __name__ == "__main__":
    main()
