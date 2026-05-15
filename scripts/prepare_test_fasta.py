"""
prepare_test_fasta.py
---------------------
Convert testdata.tsv (agree-file format, manually verified disagree entries)
into a CREATE-compatible test FASTA.

Output header format: >LeafNodeName#SequenceID
  - LeafNodeName: CREATE leaf node (e.g. Gypsy, L1, hAT) — used as ground truth
  - SequenceID:   original RepBase sequence ID

Skips entries whose (Order, Superfamily) cannot be mapped to a CREATE leaf node.

Usage:
    python scripts/prepare_test_fasta.py \
        --tsv   MAR26DATA/5ModelTest/testdata.tsv \
        --fasta MAR26DATA/0Rawdata/RepBase30.12_full.fa \
        -o      MAR26DATA/5ModelTest/test.fasta
"""

import argparse
import sys
import os
from collections import Counter

_SCRIPTS = os.path.dirname(os.path.abspath(__file__))
_REPO    = os.path.dirname(_SCRIPTS)
for _candidate in [_REPO,
                   os.path.expanduser("~/Documents/research/dr_ou/projects/create")]:
    if os.path.isfile(os.path.join(_candidate, "scripts", "tetree.py")):
        sys.path.insert(0, os.path.join(_candidate, "scripts"))
        break
sys.path.insert(0, _SCRIPTS)

from tetree import find_node_path, get_leaf_nodes

# ── TEsorter (Order, Superfamily) → CREATE leaf node ─────────────────────────
TESORTER_TO_LEAF = {
    # LTR
    ("LTR", "Gypsy"):        "Gypsy",
    ("LTR", "Copia"):        "Copia",
    ("LTR", "Bel-Pao"):      "Bel-Pao",
    ("LTR", "ERV1"):         "ERV1",
    ("LTR", "ERV2"):         "ERV2",
    ("LTR", "ERV3"):         "ERV3",
    ("LTR", "ERV4"):         "ERV4",
    ("LTR", "ERVK"):         "ERV2",
    ("LTR", "ERVL"):         "ERV3",
    ("LTR", "ERVL-MaLR"):    "ERV3",
    ("LTR", "Retrovirus"):   "ERV1",
    ("LTR", "mixture"):      None,
    ("LTR", "unknown"):      None,
    # LINE
    ("LINE", "L1"):          "L1",
    ("LINE", "CR1"):         "CR1",
    ("LINE", "I"):           "I",
    ("LINE", "Jockey"):      "Jockey",
    ("LINE", "R2"):          "R2",
    ("LINE", "RTE"):         "RTE",
    ("LINE", "RTEX"):        "RTE",
    ("LINE", "Rex1"):        "Rex1",
    ("LINE", "Tad1"):        "I",
    ("LINE", "Ingi"):        "I",
    ("LINE", "Crack"):       "I",
    ("LINE", "L2"):          "CR1",
    ("LINE", "Loa"):         "CR1",
    ("LINE", "R1"):          "R2",
    ("LINE", "R4"):          "R2",
    ("LINE", "CRE"):         "R2",
    ("LINE", "Tx1"):         "I",
    ("LINE", "Nimb"):        "L1",
    ("LINE", "Daphne"):      "I",          # Daphne ≈ I clade (knowledge base)
    ("LINE", "NeSL"):        None,
    ("LINE", "unknown"):     None,
    # SINE
    ("SINE", "SINE1/7SL"):   "SINE1/7SL",
    ("SINE", "SINE2/tRNA"):  "SINE2/tRNA",
    ("SINE", "SINE3/5S"):    "SINE3/5S",
    ("SINE", "ID"):          "ID",
    ("SINE", "unknown"):     None,
    # TIR
    ("TIR", "Tc1_mariner"):   "TcMar",
    ("TIR", "Tc1_Mariner"):   "TcMar",   # case variant
    ("TIR", "hAT"):           "hAT",
    ("TIR", "CACTA"):         "CACTA",
    ("TIR", "MULE"):          "MULE",
    ("TIR", "MULE-MuDR"):     "MULE",
    ("TIR", "MuDR_Mutator"):  "MULE",    # variant name
    ("TIR", "PIF_Harbinger"): "PIF",
    ("TIR", "PIF-Harbinger"): "PIF",
    ("TIR", "CMC"):           "TcMar",
    ("TIR", "Ginger"):        "TcMar",
    ("TIR", "Merlin"):        "TcMar",
    ("TIR", "Transib"):       "TcMar",
    ("TIR", "Kolobok"):       "hAT",
    ("TIR", "Sola1"):         "TcMar",
    ("TIR", "Sola2"):         "TcMar",
    ("TIR", "PiggyBac"):      None,
    ("TIR", "P"):             None,
    ("TIR", "unknown"):       None,
    # Helitron
    ("Helitron", "Helitron"): "Helitron",
    ("Helitron", "unknown"):  "Helitron",
    # DIRS / Penelope
    ("DIRS", "DIRS"):         "DIRS",
    ("DIRS", "Ngaro"):        "DIRS",
    ("Penelope", "unknown"):  "PLE",
    ("DIRS", "Penelope"):     "PLE",
    # Not in CREATE tree → skip
    ("TIR", "Academ"):        None,
    ("Crypton", "Crypton"):   None,
    ("Crypton", "unknown"):   None,
    ("pararetrovirus", "unknown"): None,
}

LEAF_NODES = set(get_leaf_nodes())


def load_tsv(tsv_path):
    """Yield (te_id, order, sfam) for each non-comment line."""
    with open(tsv_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            te_id = parts[0]
            order = parts[1] if len(parts) > 1 else "unknown"
            sfam  = parts[2] if len(parts) > 2 else "unknown"
            yield te_id, order, sfam


def load_repbase_fasta(fasta_path):
    """Return dict: te_id → sequence (str, no newlines)."""
    seqs = {}
    current_id = None
    current_seq = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if current_id:
                    seqs[current_id] = "".join(current_seq)
                # RepBase header: >ID\tSuperfamily\tSpecies
                current_id = line[1:].split("\t")[0].strip()
                current_seq = []
            else:
                current_seq.append(line.strip())
    if current_id:
        seqs[current_id] = "".join(current_seq)
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tsv",   required=True, help="testdata.tsv (agree-file format)")
    ap.add_argument("--fasta", required=True, help="Source RepBase FASTA (RepBase30.12_full.fa)")
    ap.add_argument("-o", "--output", required=True, help="Output test FASTA path")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    print("Loading RepBase FASTA ...", file=sys.stderr)
    seqs = load_repbase_fasta(args.fasta)
    print(f"  {len(seqs):,} sequences loaded", file=sys.stderr)

    written   = 0
    skipped   = Counter()
    per_class = Counter()

    with open(args.output, "w") as out:
        for te_id, order, sfam in load_tsv(args.tsv):
            leaf = TESORTER_TO_LEAF.get((order, sfam))
            if leaf is None:
                skipped[f"unmapped:{order}/{sfam}"] += 1
                continue
            if leaf not in LEAF_NODES:
                skipped[f"not_in_tree:{leaf}"] += 1
                continue
            seq = seqs.get(te_id)
            if seq is None:
                skipped["seq_not_found"] += 1
                continue
            out.write(f">{leaf}#{te_id}\n{seq}\n")
            written += 1
            per_class[leaf] += 1

    print(f"\n{'='*50}", file=sys.stderr)
    print(f"  Written : {written:>8,}", file=sys.stderr)
    print(f"  Skipped : {sum(skipped.values()):>8,}", file=sys.stderr)
    print(f"{'='*50}", file=sys.stderr)
    print("\nSkip reasons:", file=sys.stderr)
    for reason, n in skipped.most_common():
        print(f"  {reason:<35} {n:>6,}", file=sys.stderr)
    print("\nPer-class counts:", file=sys.stderr)
    for cls, n in sorted(per_class.items()):
        print(f"  {cls:<20} {n:>6,}", file=sys.stderr)


if __name__ == "__main__":
    main()
