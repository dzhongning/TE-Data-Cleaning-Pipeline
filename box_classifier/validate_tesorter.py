"""
validate_tesorter.py — Cross-validate TEsorter results with the text box classifier.

Two modes:
  --mode tsv    Read a TEsorter .cls.tsv file; classify the TE ID column.
                Best for RepBase (IDs are real names like AACOPIA1_I, Gypsy-3_AnSt-LTR).
                For Dfam accession IDs (DF000000001), use --id-map to supply a
                DF_accession<TAB>description mapping (built from the EMBL DE field).

  --mode fasta  Read a FASTA whose headers follow >Name|Classification|Species format.
                Classifies Name, compares with the Classification field.
                Best for dfam_curated_in_repbase_style.fa.

Usage:
  python validate_tesorter.py --mode tsv   repbase_full_merged.cls.tsv  -o repbase_validation.tsv
  python validate_tesorter.py --mode tsv   dfam_merged.cls.tsv --id-map dfam_acc2de.tsv -o dfam_validation.tsv
  python validate_tesorter.py --mode fasta dfam_curated_in_repbase_style.fa -o dfam_curated_validation.tsv
  python validate_tesorter.py --mode tsv   repbase_full_merged.cls.tsv  --disagree-only
"""

import sys
import os
import argparse
from collections import Counter

# ── ensure boxes_config / te_box_classifier are importable ──────────────────
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from te_box_classifier_segmented import classify_header


# ── box node → expected TEsorter Order ──────────────────────────────────────
BOX_TO_ORDER = {
    # LTR
    "Gypsy_LTR_retrotransposon":                "LTR",
    "Copia_LTR_retrotransposon":                "LTR",
    "Bel_Pao_LTR_retrotransposon":              "LTR",
    "Retrovirus_LTR_retrotransposon":           "LTR",
    "Endogenous_Retrovirus_LTR_retrotransposon":"LTR",
    "TRIM":                                     "LTR",
    "LARD":                                     "LTR",
    "RR_tract":                                 "LTR",
    "primer_binding_site":                      "LTR",
    "long_terminal_repeat":                     "LTR",
    "LTR_retrotransposon":                      "LTR",
    # LINE
    "LINE_element":                             "LINE",
    "R2_LINE_retrotransposon":                  "LINE",
    "Jockey_LINE_retrotransposon":              "LINE",
    "L1_LINE_retrotransposon":                  "LINE",
    "I_LINE_retrotransposon":                   "LINE",
    "RTE_LINE_retrotransposon":                 "LINE",
    # SINE
    "SINE_element":                             "SINE",
    "5S_SINE_retrotransposon":                  "SINE",
    "7SL_SINE_retrotransposon":                 "SINE",
    # DIRS / Penelope / YR
    "penelope_retrotransposon":                 "DIRS",
    "YR_retrotransposon":                       "DIRS",
    "Ngaro_YR_retrotransposon":                 "DIRS",
    # TIR
    "terminal_inverted_repeat_element":         "TIR",
    "MITE":                                     "TIR",
    "CACTA_TIR_transposon":                     "TIR",
    "Kolobok":                                  "TIR",
    "hAT_TIR_transposon":                       "TIR",
    "Mutator_TIR_transposon":                   "TIR",
    "PIF_Harbinger_TIR_transposo":              "TIR",
    "Tc1_Mariner_TIR_transposon":               "TIR",
    "P_TIR_transposon":                         "TIR",
    "piggyBac_TIR_transposon":                  "TIR",
    "polinton":                                 "TIR",
    "Transib_TIR_transposon":                   "TIR",
    "Merlin_TIR_transposon":                    "TIR",
    "terminal_inverted_repeat":                 "TIR",
    "kolobok":                                  "TIR",
    "TIR TE":                                   "TIR",
    # Helitron / Crypton
    "helitron":                                 "Helitron",
    "Crypton_YR_transposon":                    "Crypton",
    "Crypton_YR_transposon ":                   "Crypton",
    # broader classI / classII
    "classI":                                   "classI",
    "classII":                                  "classII",
    "nonLTR retrotransposons":                  "classI",
    "nonTIR retrotransposons":                  "classII",
    "TE":                                       "TE",
    "repetitive_element":                       "TE",
    # non-TE categories → mark as non_te
    "tandem_repeat":           None,
    "satellite_DNA":           None,
    "centromeric_repeat":      None,
    "knob":                    None,
    "telomeric_repeat":        None,
    "subtelomere":             None,
    "low_complexity":          None,
    "mitochondrial_DNA":       None,
    "rDNA and NOR":            None,
    "rRNA_gene":               None,
    "rDNA_intergenic_spacer_element": None,
    "cytosolic_2S_rRNA":       None,
    "cytosolic_5S_rRNA":       None,
    "cytosolic_5_8S_rRNA":     None,
    "cytosolic_16S_rRNA":      None,
    "cytosolic_18S_rRNA":      None,
    "cytosolic_23S_rRNA":      None,
    "cytosolic_25S_rRNA":      None,
    "cytosolic_28S_rRNA":      None,
    "organelle_DNA":           None,
    "chloroplast_DNA":         None,
    # catch-all
    "Unknown":                 None,
}

# Which TEsorter orders are compatible with each expected order
_COMPAT = {
    "LTR":     {"ltr"},
    "LINE":    {"line"},
    "SINE":    {"sine"},
    "DIRS":    {"dirs", "ple", "penelope"},
    "TIR":     {"tir"},
    "Helitron":{"helitron"},
    "Crypton": {"crypton"},
    "classI":  {"ltr", "line", "sine", "dirs", "ple"},
    "classII": {"tir", "helitron", "crypton"},
    "TE":      {"ltr", "line", "sine", "tir", "helitron", "dirs", "crypton", "ple"},
}


def get_concordance(box, ts_order, ts_sfam):
    """Return concordance label for one entry."""
    ts_order_l = ts_order.lower()
    ts_sfam_l  = ts_sfam.lower()

    ts_known  = not (ts_order_l == "unknown" and ts_sfam_l == "unknown")
    box_known = box != "Unknown"

    expected = BOX_TO_ORDER.get(box)   # None means non-TE or truly unknown

    if not box_known and not ts_known:
        return "both_unknown"
    if not box_known:
        return "text_unknown"          # TEsorter has answer, text does not
    if not ts_known:
        return "tesorter_unknown"      # text has answer, TEsorter does not
    if expected is None:               # text says non-TE
        return "non_te_by_text"

    allowed = _COMPAT.get(expected, set())
    if not allowed:                    # very broad node (TE / repetitive_element)
        return "agree_broad"
    if ts_order_l in allowed:
        return "agree"
    return "disagree"


# ── TSV mode ────────────────────────────────────────────────────────────────
def load_id_map(map_path):
    """Load accession→description TSV (e.g. Dfam dfam_acc2de.tsv)."""
    id_map = {}
    with open(map_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t", 1)
            if len(parts) == 2:
                id_map[parts[0]] = parts[1]
    return id_map


def open_split_writers(split_dir, prefix, tsv_header):
    """Open one file per concordance category; return dict[category] -> file handle."""
    categories = ["agree", "disagree", "text_unknown", "non_te_by_text",
                  "tesorter_unknown", "both_unknown", "non_te_by_text"]
    # deduplicate while preserving order
    seen = set()
    cats = []
    for c in categories:
        if c not in seen:
            cats.append(c)
            seen.add(c)
    writers = {}
    for cat in cats:
        path = os.path.join(split_dir, f"{prefix}_{cat}.tsv")
        fh = open(path, "w")
        fh.write(tsv_header + "\n")
        writers[cat] = fh
    return writers


def process_tsv(path, disagree_only, out, id_map=None, split_writers=None):
    header_line = None
    counts = Counter()

    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("#") and header_line is None:
                header_line = line + "\tTextName\tTextBox\tConcordance"
                if out:
                    out.write(header_line + "\n")
                continue
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            te_id    = parts[0]
            ts_order = parts[1] if len(parts) > 1 else "unknown"
            ts_sfam  = parts[2] if len(parts) > 2 else "unknown"

            text_name = id_map.get(te_id, te_id) if id_map else te_id

            box         = classify_header(text_name)
            concordance = get_concordance(box, ts_order, ts_sfam)
            counts[concordance] += 1

            output_line = f"{line}\t{text_name}\t{box}\t{concordance}"

            if split_writers:
                # write to per-category file; unknown categories go to a catch-all
                w = split_writers.get(concordance) or split_writers.get("both_unknown")
                if w:
                    w.write(output_line + "\n")

            if out and (not disagree_only or concordance == "disagree"):
                out.write(output_line + "\n")

    return counts


# ── FASTA mode ───────────────────────────────────────────────────────────────
def process_fasta(path: str, disagree_only: bool, out):
    """
    Expects headers: >Name|Classification|Species
    Classifies Name; compares with Classification (EDTA/RepBase style like SINE/MIR or LTR/Gypsy).
    """
    out.write("#TE\tFASTA_Classification\tTextBox\tConcordance\n")
    counts: Counter = Counter()

    with open(path) as fh:
        for raw in fh:
            if not raw.startswith(">"):
                continue
            header = raw.strip()[1:]
            parts = header.split("|")
            name   = parts[0].strip()
            fa_cls = parts[1].strip() if len(parts) > 1 else "unknown"

            # Derive a rough TEsorter-like Order from the FASTA classification field
            # e.g. "SINE/MIR" → order="SINE", sfam="MIR"
            #      "LTR/Gypsy" → order="LTR", sfam="Gypsy"
            fa_parts = fa_cls.replace("\\", "/").split("/")
            ts_order = fa_parts[0] if fa_parts else "unknown"
            ts_sfam  = fa_parts[1] if len(fa_parts) > 1 else "unknown"

            box         = classify_header(name)
            concordance = get_concordance(box, ts_order, ts_sfam)
            counts[concordance] += 1

            if disagree_only and concordance != "disagree":
                continue

            out.write(f"{name}\t{fa_cls}\t{box}\t{concordance}\n")

    return counts


# ── summary ──────────────────────────────────────────────────────────────────
def print_summary(counts: Counter):
    total = sum(counts.values())
    print(f"\n{'='*55}", file=sys.stderr)
    print(f"{'Concordance summary':^55}", file=sys.stderr)
    print(f"{'='*55}", file=sys.stderr)
    for label in ["agree", "agree_broad", "disagree", "text_unknown",
                  "tesorter_unknown", "both_unknown", "non_te_by_text"]:
        n = counts.get(label, 0)
        pct = n / total * 100 if total else 0
        print(f"  {label:<28} {n:>8,}  ({pct:5.1f}%)", file=sys.stderr)
    other = {k: v for k, v in counts.items()
             if k not in ["agree", "agree_broad", "disagree", "text_unknown",
                          "tesorter_unknown", "both_unknown", "non_te_by_text"]}
    for label, n in sorted(other.items()):
        pct = n / total * 100 if total else 0
        print(f"  {label:<28} {n:>8,}  ({pct:5.1f}%)", file=sys.stderr)
    print(f"  {'─'*44}", file=sys.stderr)
    print(f"  {'Total':<28} {total:>8,}", file=sys.stderr)
    print(f"{'='*55}\n", file=sys.stderr)


# ── CLI ──────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="TEsorter .cls.tsv (tsv mode) or FASTA (fasta mode)")
    ap.add_argument("--mode", choices=["tsv", "fasta"], default="tsv",
                    help="Input format (default: tsv)")
    ap.add_argument("-o", "--output", default="-",
                    help="Output TSV path (default: stdout)")
    ap.add_argument("--disagree-only", action="store_true",
                    help="Only output entries where TEsorter and text classifier disagree")
    ap.add_argument("--id-map", dest="id_map",
                    help="TSV file mapping TE accession → description (for Dfam DF* IDs).")
    ap.add_argument("--split-dir", dest="split_dir",
                    help="Directory to write one TSV per concordance category "
                         "(<prefix>_agree.tsv, <prefix>_disagree.tsv, etc.). "
                         "The prefix is the input filename stem.")
    args = ap.parse_args()

    id_map = None
    if args.id_map:
        print(f"Loading ID map from {args.id_map} ...", file=sys.stderr)
        id_map = load_id_map(args.id_map)
        print(f"  Loaded {len(id_map):,} entries.", file=sys.stderr)

    out = open(args.output, "w") if args.output != "-" else sys.stdout

    split_writers = None
    if args.split_dir:
        os.makedirs(args.split_dir, exist_ok=True)
        prefix = os.path.splitext(os.path.basename(args.input))[0]
        # We need the header line; peek at it
        with open(args.input) as _f:
            for _l in _f:
                if _l.startswith("#"):
                    _hdr = _l.rstrip("\n") + "\tTextName\tTextBox\tConcordance"
                    break
        split_writers = open_split_writers(args.split_dir, prefix, _hdr)
        print(f"Split output → {args.split_dir}/{prefix}_*.tsv", file=sys.stderr)

    try:
        if args.mode == "tsv":
            counts = process_tsv(args.input, args.disagree_only,
                                 out if args.output != "-" or not args.split_dir else None,
                                 id_map=id_map, split_writers=split_writers)
        else:
            counts = process_fasta(args.input, args.disagree_only, out)
    finally:
        if out is not sys.stdout:
            out.close()
        if split_writers:
            for fh in split_writers.values():
                fh.close()

    print_summary(counts)


if __name__ == "__main__":
    main()
