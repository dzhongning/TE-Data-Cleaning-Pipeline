#!/usr/bin/env python3
"""
Merge and deduplicate TEsorter cls.tsv results from multiple databases.

Priority rules per sequence:
  1. Fewest 'unknown' fields across Order/Superfamily/Clade
  2. Among ties, prefer the database most specialized for that TE Order:
       LTR / DIRS / Penelope / pararetrovirus -> rexdb-plant
       LINE                                   -> rexdb-line
       TIR / Helitron                         -> rexdb-pnas
       SINE                                   -> sine
       unknown order                          -> rexdb-plant > rexdb-pnas > rexdb-line > sine
  3. Among still-tied, prefer more domains annotated

Usage:
  python merge_tesorter_results.py \\
      --inputs repbase_full_rexdb-plant.cls.tsv rexdb-pnas.cls.tsv rexdb-line.cls.tsv \\
      --db-names rexdb-plant rexdb-pnas rexdb-line \\
      --output repbase_full_merged.cls.tsv
"""

import argparse
import sys
from pathlib import Path

# Database priority by TE Order (lower = higher priority)
ORDER_DB_PRIORITY = {
    "LTR":           ["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"],
    "pararetrovirus":["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"],
    "DIRS":          ["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"],
    "Penelope":      ["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"],
    "LINE":          ["rexdb-line",  "rexdb-plant", "rexdb-pnas", "sine"],
    "SINE":          ["sine",        "rexdb-line",  "rexdb-plant", "rexdb-pnas"],
    "TIR":           ["rexdb-pnas",  "rexdb-plant", "rexdb-line", "sine"],
    "Helitron":      ["rexdb-pnas",  "rexdb-plant", "rexdb-line", "sine"],
    "mixture":       ["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"],
    "unknown":       ["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"],
}
DEFAULT_PRIORITY = ["rexdb-plant", "rexdb-pnas", "rexdb-line", "sine"]


def count_unknowns(row):
    """Count 'unknown' in Order, Superfamily, Clade (columns 1-3)."""
    return sum(1 for f in row[1:4] if f.lower() == "unknown")


def domain_count(row):
    """Number of domains annotated (column 6)."""
    if len(row) < 7 or not row[6].strip():
        return 0
    return len(row[6].strip().split())


def db_rank(db_name, order):
    priority = ORDER_DB_PRIORITY.get(order, DEFAULT_PRIORITY)
    try:
        return priority.index(db_name)
    except ValueError:
        return len(priority)


def is_better(candidate_row, candidate_db, current_row, current_db):
    """Return True if candidate should replace current."""
    cand_unk = count_unknowns(candidate_row)
    curr_unk = count_unknowns(current_row)

    if cand_unk != curr_unk:
        return cand_unk < curr_unk  # fewer unknowns wins

    # Same unknown count: use order-specific db priority
    order = candidate_row[1] if candidate_row[1].lower() != "unknown" else current_row[1]
    cand_rank = db_rank(candidate_db, order)
    curr_rank = db_rank(current_db, order)

    if cand_rank != curr_rank:
        return cand_rank < curr_rank  # lower rank = higher priority

    # Still tied: more domains wins
    return domain_count(candidate_row) > domain_count(current_row)


def read_cls_tsv(path, db_name):
    records = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                continue
            row = line.split("\t")
            if len(row) < 6:
                continue
            te_id = row[0]
            records[te_id] = (row, db_name)
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", nargs="+", required=True)
    parser.add_argument("--db-names", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    if len(args.inputs) != len(args.db_names):
        sys.exit("ERROR: --inputs and --db-names must have the same number of elements")

    merged = {}  # te_id -> (row, db_name)

    for path, db_name in zip(args.inputs, args.db_names):
        p = Path(path)
        if not p.exists():
            print(f"WARNING: {path} not found, skipping", file=sys.stderr)
            continue
        records = read_cls_tsv(path, db_name)
        print(f"  {db_name}: {len(records)} records", file=sys.stderr)

        for te_id, (row, db) in records.items():
            if te_id not in merged:
                merged[te_id] = (row, db)
            else:
                curr_row, curr_db = merged[te_id]
                if is_better(row, db, curr_row, curr_db):
                    merged[te_id] = (row, db)

    # Write output
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("#TE\tOrder\tSuperfamily\tClade\tComplete\tStrand\tDomains\t#source_db\n")
        for te_id, (row, db) in sorted(merged.items()):
            # Pad to 7 columns if needed
            while len(row) < 7:
                row.append("")
            out.write("\t".join(row[:7]) + f"\t{db}\n")

    # Summary stats
    from collections import Counter
    order_counts = Counter(row[1] for row, _ in merged.values())
    db_counts = Counter(db for _, db in merged.values())
    unk_counts = Counter(count_unknowns(row) for row, _ in merged.values())

    print(f"\nTotal merged: {len(merged)} unique sequences", file=sys.stderr)
    print("\nBy source database:", file=sys.stderr)
    for db, cnt in db_counts.most_common():
        print(f"  {db}: {cnt}", file=sys.stderr)
    print("\nBy Order:", file=sys.stderr)
    for order, cnt in order_counts.most_common():
        print(f"  {order}: {cnt}", file=sys.stderr)
    print("\nUnknown field count (0=fully classified):", file=sys.stderr)
    for unk, cnt in sorted(unk_counts.items()):
        print(f"  {unk} unknowns: {cnt}", file=sys.stderr)


if __name__ == "__main__":
    main()
