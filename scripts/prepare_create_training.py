"""
prepare_create_training.py
--------------------------
Build a CREATE-format training FASTA from TEsorter validation results.

Steps:
  1. Read agree.tsv  (both classifiers agree)
     + text_unknown.tsv filtered to Domains != "none" (TEsorter has domain evidence)
  2. Map TEsorter Order/Superfamily → CREATE leaf node → full @-path via find_node_path()
  3. Extract matching sequences from the source FASTA
  4. Write output FASTA with headers: >ID|TE@ClassI@LTR@Gypsy|Species

Usage (RepBase):
  python prepare_create_training.py \\
      --agree    MAR26DATA/2Tokencheck/repbase_full_merged.cls_agree.tsv \\
      --unknown  MAR26DATA/2Tokencheck/repbase_full_merged.cls_text_unknown.tsv \\
      --fasta    MAR26DATA/0Rawdata/RepBase30.12_full.fa \\
      --fasta-fmt repbase \\
      -o         MAR26DATA/3TrainingReady/repbase_create.fa

Usage (Dfam — run after extracting Dfam sequences to a local FASTA with DF headers):
  python prepare_create_training.py \\
      --agree    MAR26DATA/2Tokencheck/dfam_merged.cls_agree.tsv \\
      --unknown  MAR26DATA/2Tokencheck/dfam_merged.cls_text_unknown.tsv \\
      --fasta    MAR26DATA/0Rawdata/dfam_sequences.fa \\
      --fasta-fmt dfam \\
      -o         MAR26DATA/3TrainingReady/dfam_create.fa
"""

import sys
import os
import argparse
from collections import Counter

# ── make create scripts importable ──────────────────────────────────────────
_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..",
                                     "research", "dr_ou", "projects", "create"))
# Try common locations
for _candidate in [
    _REPO,
    os.path.expanduser("~/Documents/research/dr_ou/projects/create"),
    os.path.abspath(os.path.join(os.path.dirname(__file__), "..")),
]:
    _scripts = os.path.join(_candidate, "scripts")
    if os.path.isfile(os.path.join(_scripts, "tetree.py")):
        sys.path.insert(0, _scripts)
        break

from tetree import find_node_path


# ── TEsorter Order/Superfamily → CREATE leaf node name ──────────────────────
# None  = drop (no CREATE equivalent or too ambiguous)
# str   = CREATE leaf node name (passed to find_node_path)
TESORTER_TO_CREATE: dict = {
    # LTR
    ("LTR", "Gypsy"):        "Gypsy",
    ("LTR", "Copia"):        "Copia",
    ("LTR", "Bel-Pao"):      "Bel-Pao",
    ("LTR", "ERV1"):         "ERV1",
    ("LTR", "ERV2"):         "ERV2",
    ("LTR", "ERV3"):         "ERV3",
    ("LTR", "ERV4"):         "ERV4",
    ("LTR", "ERVK"):         "ERV2",       # ERVK ≈ ERV2
    ("LTR", "ERVL"):         "ERV3",       # ERVL ≈ ERV3
    ("LTR", "ERVL-MaLR"):    "ERV3",
    ("LTR", "Retrovirus"):   "ERV1",
    ("LTR", "mixture"):      None,         # mixed, skip
    ("LTR", "unknown"):      None,
    # LINE
    ("LINE", "L1"):          "L1",
    ("LINE", "CR1"):         "CR1",
    ("LINE", "I"):           "I",
    ("LINE", "Jockey"):      "Jockey",
    ("LINE", "R2"):          "R2",
    ("LINE", "RTE"):         "RTE",
    ("LINE", "RTEX"):        "RTE",        # RTEX is RTE-related
    ("LINE", "Rex1"):        "Rex1",
    ("LINE", "Tad1"):        "I",          # Tad1 ≈ I clade
    ("LINE", "Ingi"):        "I",          # Ingi ≈ I clade
    ("LINE", "Crack"):       "I",          # Crack ≈ I clade
    ("LINE", "L2"):          "CR1",        # L2 ≈ CR1-like
    ("LINE", "Loa"):         "CR1",        # Loa ≈ CR1-like
    ("LINE", "R1"):          "R2",         # R1 ≈ R2 clade
    ("LINE", "R4"):          "R2",         # R4 ≈ R2 clade
    ("LINE", "CRE"):         "R2",         # CRE ≈ R2 clade
    ("LINE", "Tx1"):         "I",          # Tx1 ≈ I clade
    ("LINE", "Nimb"):        "L1",         # Nimb ≈ L1-like
    ("LINE", "NeSL"):        None,         # unusual, skip
    ("LINE", "unknown"):     None,
    # SINE
    ("SINE", "SINE1/7SL"):   "SINE1/7SL",
    ("SINE", "SINE2/tRNA"):  "SINE2/tRNA",
    ("SINE", "SINE3/5S"):    "SINE3/5S",
    ("SINE", "ID"):          "ID",
    ("SINE", "unknown"):     None,         # can't determine subtype
    # TIR
    ("TIR", "Tc1_mariner"):   "TcMar",
    ("TIR", "hAT"):           "hAT",
    ("TIR", "CACTA"):         "CACTA",
    ("TIR", "MULE"):          "MULE",
    ("TIR", "MULE-MuDR"):     "MULE",
    ("TIR", "PIF_Harbinger"): "PIF",
    ("TIR", "PIF-Harbinger"): "PIF",
    ("TIR", "CMC"):           "TcMar",     # CMC (CMC-EnSpm) ≈ TcMar
    ("TIR", "Ginger"):        "TcMar",     # Ginger ≈ TcMar clade
    ("TIR", "Merlin"):        "TcMar",     # Merlin ≈ TcMar clade
    ("TIR", "Transib"):       "TcMar",     # Transib ≈ TcMar clade
    ("TIR", "Kolobok"):       "hAT",       # Kolobok ≈ hAT-related
    ("TIR", "Sola1"):         "TcMar",     # Sola ≈ TcMar-related
    ("TIR", "Sola2"):         "TcMar",
    ("TIR", "PiggyBac"):      None,        # no CREATE equivalent
    ("TIR", "P"):             None,
    ("TIR", "unknown"):       None,
    # Helitron
    ("Helitron", "Helitron"): "Helitron",
    ("Helitron", "unknown"):  "Helitron",  # Order is clear even if Sfam unknown
    # DIRS/PLE
    ("DIRS", "DIRS"):        "DIRS",
    ("DIRS", "Ngaro"):       "DIRS",
    ("Penelope", "unknown"): "PLE",        # Penelope = PLE in CREATE
    ("DIRS", "Penelope"):    "PLE",
    # No CREATE equivalent
    ("pararetrovirus", "unknown"): None,
    ("Crypton", "Crypton"):        None,
    ("Crypton", "unknown"):        None,
}


def get_create_path(order, sfam):
    """Return the CREATE @-path string, or None if not mappable."""
    node_name = TESORTER_TO_CREATE.get((order, sfam))
    if node_name is None:
        return None
    try:
        return find_node_path(node_name)          # e.g. "TE@ClassI@LTR@Gypsy"
    except Exception:
        return None


# ── load TSV files into filtered ID → path dict ─────────────────────────────
def load_tsv(path, require_domains=False):
    """
    Returns dict: te_id → create_path
    require_domains: if True, skip rows where Domains column == "none"
    """
    result = {}
    skipped = Counter()
    with open(path) as fh:
        for raw in fh:
            if raw.startswith("#") or not raw.strip():
                continue
            parts = raw.rstrip("\n").split("\t")
            te_id    = parts[0]
            order    = parts[1] if len(parts) > 1 else "unknown"
            sfam     = parts[2] if len(parts) > 2 else "unknown"
            domains  = parts[6] if len(parts) > 6 else "none"

            if require_domains and domains.strip().lower() == "none":
                skipped["no_domains"] += 1
                continue

            path_str = get_create_path(order, sfam)
            if path_str is None:
                skipped[f"unmapped:{order}/{sfam}"] += 1
                continue

            result[te_id] = path_str

    return result, skipped


# ── FASTA parsers ─────────────────────────────────────────────────────────────
def parse_fasta_repbase(fasta_path, id_to_path):
    """
    RepBase header: >ID\tSuperfamily\tSpecies
    Yields (te_id, create_path, species, seq)
    """
    current_id = current_species = current_seq = None
    current_path = None

    def emit():
        if current_id and current_path and current_seq:
            yield (current_id, current_path, current_species, current_seq)

    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if current_id and current_path and current_seq:
                    yield (current_id, current_path, current_species, current_seq)
                fields = line[1:].rstrip("\n").split("\t")
                te_id = fields[0].strip()
                species = fields[2].strip().replace(" ", "_") if len(fields) > 2 else "unknown"
                current_id      = te_id
                current_path    = id_to_path.get(te_id)
                current_species = species
                current_seq     = []
            else:
                if current_seq is not None:
                    current_seq.append(line.rstrip("\n"))

    if current_id and current_path and current_seq:
        yield (current_id, current_path, current_species, current_seq)


def parse_fasta_dfam(fasta_path, id_to_path):
    """
    Dfam header: >DF000000001 (bare accession)
    Yields (te_id, create_path, species, seq)
    """
    current_id = current_seq = None
    current_path = current_species = None

    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if current_id and current_path and current_seq:
                    yield (current_id, current_path, current_species, current_seq)
                te_id = line[1:].split()[0].strip()
                current_id      = te_id
                current_path    = id_to_path.get(te_id)
                current_species = "unknown"
                current_seq     = []
            else:
                if current_seq is not None:
                    current_seq.append(line.rstrip("\n"))

    if current_id and current_path and current_seq:
        yield (current_id, current_path, current_species, current_seq)


# ── main ─────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--agree",   required=True, help="*_agree.tsv from validate_tesorter.py")
    ap.add_argument("--unknown", required=True, help="*_text_unknown.tsv from validate_tesorter.py")
    ap.add_argument("--fasta",   required=True, help="Source FASTA file with sequences")
    ap.add_argument("--fasta-fmt", choices=["repbase", "dfam"], default="repbase",
                    help="FASTA header format (default: repbase)")
    ap.add_argument("-o", "--output", required=True, help="Output CREATE-format FASTA")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    print("Loading agree.tsv ...", file=sys.stderr)
    agree_map, agree_skip = load_tsv(args.agree, require_domains=False)
    print(f"  Loaded {len(agree_map):,}  (skipped: {sum(agree_skip.values()):,})", file=sys.stderr)

    print("Loading text_unknown.tsv (filtering Domains != none) ...", file=sys.stderr)
    unknown_map, unk_skip = load_tsv(args.unknown, require_domains=True)
    print(f"  Loaded {len(unknown_map):,}  (skipped: {sum(unk_skip.values()):,})", file=sys.stderr)

    # Merge; agree takes priority if both have the same ID
    id_to_path = {**unknown_map, **agree_map}
    print(f"\nTotal unique IDs to extract: {len(id_to_path):,}", file=sys.stderr)

    # Report top skipped categories
    all_skip = agree_skip + unk_skip
    top_skip = all_skip.most_common(10)
    if top_skip:
        print("\nTop skip reasons:", file=sys.stderr)
        for reason, n in top_skip:
            print(f"  {reason:<35} {n:>8,}", file=sys.stderr)

    print(f"\nScanning {args.fasta} ...", file=sys.stderr)
    parser = parse_fasta_repbase if args.fasta_fmt == "repbase" else parse_fasta_dfam

    written = 0
    not_found = 0
    path_counts = Counter()

    with open(args.output, "w") as out:
        for record in parser(args.fasta, id_to_path):
            te_id, create_path, species, seq_lines = record
            seq = "".join(seq_lines)
            if not seq:
                continue
            out.write(f">{te_id}|{create_path}|{species}\n")
            out.write(seq + "\n")
            written += 1
            path_counts[create_path] += 1

    # IDs in id_to_path but not found in FASTA
    not_found = len(id_to_path) - written

    print(f"\n{'='*55}", file=sys.stderr)
    print(f"  Sequences written : {written:>10,}", file=sys.stderr)
    print(f"  IDs not in FASTA  : {not_found:>10,}", file=sys.stderr)
    print(f"{'='*55}", file=sys.stderr)
    print("\nPer-path counts (top 20):", file=sys.stderr)
    for p, n in path_counts.most_common(20):
        print(f"  {p:<45} {n:>8,}", file=sys.stderr)


if __name__ == "__main__":
    main()
