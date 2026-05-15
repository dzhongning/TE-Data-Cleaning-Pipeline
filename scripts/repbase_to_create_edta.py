#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Repbase -> CREATE FASTA formatter with EDTA ontology mapping.

Python: 3.10+
Only uses standard library.

Inputs:
  1) EDTA ontology file: TE_Sequence_Ontology.txt
  2) Repbase FASTA: repbase.fa / .fasta / .fa.gz
  3) Repbase EMBL: .embl (concatenated) OR .tar containing many .embl files

Outputs:
  - <out_prefix>.create.fa
  - <out_prefix>.map.tsv
  - <out_prefix>.unmapped.tsv
  - <out_prefix>.ambiguous.tsv
  - prints summary stats

Usage example:
  python repbase_to_create_edta.py \
    --edta_ontology TE_Sequence_Ontology.txt \
    --repbase_fasta RepBase30.12.fasta \
    --repbase_embl RepBase31.01.embl.tar \
    --out_prefix repbase_edta

"""

from __future__ import annotations

import argparse
import gzip
import io
import re
import tarfile
import sys
from dataclasses import dataclass
from collections import Counter, defaultdict
from statistics import median


# ----------------------------
# Normalization utilities
# ----------------------------

_BRACKET_RE = re.compile(r"\([^)]*\)")
_MULTI_SLASH_RE = re.compile(r"/{2,}")
_MULTI_SPACE_RE = re.compile(r"\s+")


def normalize_label(
    s: str,
    sep: str = "/",
    remove_brackets: bool = True,
) -> str:
    """
    Normalize label string:
    - lower
    - optionally remove (...) parts
    - replace _, -, . with sep
    - collapse multiple seps
    - collapse spaces
    - strip leading/trailing seps/spaces
    """
    if s is None:
        return ""
    s = s.strip()
    if not s:
        return ""

    if remove_brackets:
        s = _BRACKET_RE.sub("", s)

    s = s.lower()
    # Replace separators
    # Keep existing "/" as canonical; convert "_-." to "/"
    s = s.replace("_", sep).replace("-", sep).replace(".", sep)
    # Convert whitespace to single space first, then optionally to sep where needed later
    s = _MULTI_SPACE_RE.sub(" ", s).strip()

    # Turn spaces around separators into sep
    # e.g. "mariner tc1" is not safe to join as "/" always; keep spaces as spaces.
    # But for matching we prefer sep, so we can replace spaces with sep too,
    # except when it would create empty tokens.
    s = s.replace(" ", sep)

    # Collapse multiple seps
    s = _MULTI_SLASH_RE.sub(sep, s)
    s = s.strip(sep).strip()

    return s


def path_depth(label: str) -> int:
    """Depth by counting '/' segments; no '/' => depth 1 if non-empty."""
    if not label:
        return 0
    return label.count("/") + 1


def safe_species_id(os_line: str) -> str:
    """
    Convert organism string into Species_ID like Genus_species.
    Example: "Anopheles gambiae (African malaria mosquito)" -> "Anopheles_gambiae"
    """
    if not os_line:
        return "UnknownSpecies"
    # remove bracket parts
    s = _BRACKET_RE.sub("", os_line).strip()
    # remove punctuation that may split tokens weirdly
    s = re.sub(r"[;,]", " ", s)
    s = _MULTI_SPACE_RE.sub(" ", s).strip()
    parts = s.split()
    if len(parts) < 2:
        # fallback: single token
        token = re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
        return token if token else "UnknownSpecies"
    genus = parts[0]
    species = parts[1]
    genus = genus[:1].upper() + genus[1:].lower()
    species = species.lower()
    return f"{genus}_{species}"


def sanitize_id(s: str) -> str:
    """Make an ID safe for CREATE header (avoid '|', spaces)."""
    s = s.strip()
    s = s.replace("|", "_")
    s = re.sub(r"\s+", "_", s)
    return s if s else "UNKNOWN_ID"


# ----------------------------
# EDTA ontology parsing
# ----------------------------

@dataclass(frozen=True)
class OntologyRecord:
    canonical: str
    so_id: str
    synonyms: tuple[str, ...]
    preferred_label: str  # used as TE_type output
    preferred_depth: int


def parse_edta_ontology(path: str) -> tuple[dict[str, list[OntologyRecord]], list[OntologyRecord]]:
    """
    Parse EDTA TE_Sequence_Ontology.txt.
    Return:
      - syn_norm -> list[OntologyRecord] (to detect ambiguous synonyms)
      - all_records
    """
    records: list[OntologyRecord] = []
    syn2recs: dict[str, list[OntologyRecord]] = defaultdict(list)

    def split_line(line: str) -> tuple[str, str, str] | None:
        line = line.strip()
        if not line or line.startswith("#"):
            return None
        # Try tab split first
        if "\t" in line:
            parts = line.split("\t")
            if len(parts) >= 3:
                return parts[0].strip(), parts[1].strip(), "\t".join(parts[2:]).strip()
        # Else split by >=2 spaces
        parts = re.split(r"\s{2,}", line, maxsplit=2)
        if len(parts) >= 3:
            return parts[0].strip(), parts[1].strip(), parts[2].strip()
        # Fallback: first two whitespace tokens + rest
        toks = line.split()
        if len(toks) >= 3:
            return toks[0], toks[1], " ".join(toks[2:])
        return None

    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for raw in f:
            res = split_line(raw)
            if res is None:
                continue
            canonical, so_id, syn_str = res
            # synonyms list usually comma-separated
            syns = [x.strip() for x in syn_str.split(",") if x.strip()]
            # ensure canonical is included
            if canonical and canonical not in syns:
                syns = [canonical] + syns

            # Determine preferred label for output:
            # Prefer path-like synonyms containing '/', choosing the most general (shallowest) form.
            path_like = []
            for s in syns:
                if "/" in s:
                    path_like.append(s.strip())
            if path_like:
                # Prefer the shallowest (most general) path-like synonym.
                # Use original '/' count — normalization inflates depth by
                # converting hyphens/underscores to '/', which splits compound
                # names like "Gypsy-Troyka" into extra segments.
                min_depth = min(x.count("/") for x in path_like)
                shallow = [x for x in path_like if x.count("/") == min_depth]

                # Among shallowest, prefer standard EDTA-style prefixes
                preferred_prefixes = ("LTR/", "LINE/", "SINE/", "DNA/", "TIR/", "nonLTR/", "YR/")
                standard = [x for x in shallow if x.startswith(preferred_prefixes)]
                pool = standard if standard else shallow

                # Prefer labels whose post-'/' part matches the canonical family name
                family_hint = canonical.split("_")[0].lower()
                family_match = [x for x in pool if family_hint in x.lower()]
                preferred_label = family_match[0] if family_match else pool[0]
            else:
                preferred_label = canonical

            # Use max normalized depth across ALL synonyms (including canonical)
            # so child records (e.g. Copia depth 3) always outrank parents (e.g. LTR depth 2)
            all_depths = [path_depth(normalize_label(s)) for s in syns if normalize_label(s)]
            max_depth = max(all_depths) if all_depths else 0

            rec = OntologyRecord(
                canonical=canonical,
                so_id=so_id,
                synonyms=tuple(syns),
                preferred_label=preferred_label,
                preferred_depth=max_depth,
            )
            records.append(rec)

            # map all synonyms (normalized) -> rec
            for s in syns:
                sn = normalize_label(s)
                if not sn:
                    continue
                syn2recs[sn].append(rec)

    return syn2recs, records


# ----------------------------
# FASTA parsing + cleaning
# ----------------------------

def open_maybe_gzip(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="ignore")
    return open(path, "r", encoding="utf-8", errors="ignore")


def fasta_iter(path: str):
    """
    Yield (header, seq) from FASTA.
    header WITHOUT leading '>'
    seq as raw concatenated string
    """
    with open_maybe_gzip(path) as f:
        header = None
        chunks = []
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        if header is not None:
            yield header, "".join(chunks)


def wrap_seq(seq: str, width: int = 60) -> str:
    return "\n".join(seq[i:i+width] for i in range(0, len(seq), width))


def clean_sequence(seq: str, keep_acgtn_only: bool = True) -> str:
    seq = seq.strip()
    if not seq:
        return ""
    seq = seq.upper()
    if keep_acgtn_only:
        # replace anything not A/C/G/T/N with N
        seq = re.sub(r"[^ACGTN]", "N", seq)
    return seq


# ----------------------------
# EMBL parsing (tar or file)
# ----------------------------

def parse_embl_species_map(embl_path: str, wanted_ids: set[str]) -> dict[str, str]:
    """
    Build mapping: entry_id -> Species_ID (Genus_species).
    Parse OS lines preferentially. Only store records whose ID in wanted_ids.
    Supports:
      - .tar containing many .embl-like entries
      - plain concatenated .embl file
    """
    mapping: dict[str, str] = {}

    def parse_stream(stream: io.TextIOBase):
        current_id = None
        os_lines = []
        for line in stream:
            if line.startswith("ID"):
                # ID   NAME ...
                m = re.match(r"ID\s+(\S+)", line)
                if m:
                    current_id = m.group(1)
                    os_lines = []
            elif line.startswith("OS"):
                # OS   Organism ...
                os_lines.append(line[2:].strip())
            elif line.startswith("//"):
                if current_id and current_id in wanted_ids:
                    # build species_id
                    os_text = " ".join(os_lines).strip()
                    spid = safe_species_id(os_text) if os_text else "UnknownSpecies"
                    mapping[current_id] = spid
                current_id = None
                os_lines = []
        # handle file without trailing //
        if current_id and current_id in wanted_ids and current_id not in mapping:
            os_text = " ".join(os_lines).strip()
            mapping[current_id] = safe_species_id(os_text) if os_text else "UnknownSpecies"

    if embl_path.endswith(".tar") or embl_path.endswith(".tar.gz") or embl_path.endswith(".tgz"):
        mode = "r:gz" if (embl_path.endswith(".tar.gz") or embl_path.endswith(".tgz")) else "r"
        with tarfile.open(embl_path, mode) as tar:
            for member in tar.getmembers():
                if not member.isfile():
                    continue
                # Many members are small embl entries; skip huge non-text by name heuristics if needed
                f = tar.extractfile(member)
                if f is None:
                    continue
                # Use latin-1 tolerant decoding
                with io.TextIOWrapper(f, encoding="utf-8", errors="ignore") as txt:
                    parse_stream(txt)
    else:
        with open_maybe_gzip(embl_path) as f:
            parse_stream(f)

    return mapping


# ----------------------------
# Repbase header parsing + candidate extraction
# ----------------------------

ROOT_PREFIXES = (
    "dna", "line", "sine", "ltr", "tir", "rc", "helitron", "mite",
    "erv", "nonltr", "retroposon", "satellite", "simple", "rte",
)

# Rule A: capture path-like tokens with known roots (including Unknown/)
RULE_A_RE = re.compile(
    r"(?:(?:DNA|LINE|SINE|LTR|TIR|RC|Helitron|MITE|ERV|NonLTR|Retroposon|Unknown)"
    r"(?:/[A-Za-z0-9_.-]+)+)"
)

# Quick species detection (Genus species)
SPECIES_RE = re.compile(r"\b([A-Z][a-z]+)\s+([a-z]{2,})\b")


def extract_id_rawlabel_species(header: str) -> tuple[str, str, str]:
    """
    Basic extraction from Repbase FASTA header.
    - ID: first token
    - raw_te_label: best-effort (may be empty)
    - species: best-effort "Genus species" if present
    """
    header = header.strip()
    if not header:
        return "UNKNOWN", "", ""

    toks = header.split()
    rep_id = toks[0]
    rest = header[len(rep_id):].strip()

    # best-effort species from tail (search last occurrence)
    species = ""
    ms = list(SPECIES_RE.finditer(rest))
    if ms:
        genus, sp = ms[-1].group(1), ms[-1].group(2)
        species = f"{genus} {sp}"

    # best-effort raw label (first path-like or second token)
    raw_label = ""
    ma = RULE_A_RE.search(rest)
    if ma:
        raw_label = ma.group(0)
    else:
        # second token candidate
        if len(toks) >= 2:
            raw_label = toks[1]

    return rep_id, raw_label, species


def extract_candidate_tokens(header: str) -> list[str]:
    """
    Apply rules A/B/C/D to extract candidate TE label tokens from header.
    Returns a list of raw candidate strings (not normalized).
    """
    header = header.strip()
    toks = header.split()
    if not toks:
        return ["Unknown"]

    rep_id = toks[0]
    rest = header[len(rep_id):].strip()
    candidates: list[str] = []

    # Rule A: any path-like token with known roots
    for m in RULE_A_RE.finditer(rest):
        candidates.append(m.group(0))

    # Rule B: second token if looks like X/Y
    if len(toks) >= 2:
        t2 = toks[1]
        if "/" in t2 and re.match(r"^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+$", t2):
            candidates.append(t2)

    # Rule C: keyword hints (single words)
    # Keep this list modest; fuzzy stage will map these keywords to EDTA labels.
    keyword_list = [
        "gypsy", "copia", "bel", "erv", "cacta", "mutator", "mule",
        "mariner", "tc1", "hat", "piggybac", "pif", "harbinger",
        "helitron", "cr1", "r1", "jockey", "rte", "penelope",
        "sine", "line", "ltr", "tir",
    ]
    low = header.lower()
    for kw in keyword_list:
        if re.search(rf"(?<![a-z]){re.escape(kw)}(?![a-z])", low):
            candidates.append(kw)

    # Rule E: substring search on ID for common TE keywords
    # Catches embedded keywords (e.g. ATLINE->line, RTEX->rte, SIMPLEHAT->hat)
    id_low = rep_id.lower()
    for kw in keyword_list:
        if kw in id_low:
            candidates.append(kw)

    # de-dup while preserving order
    seen = set()
    out = []
    for c in candidates:
        c = c.strip()
        if not c:
            continue
        if c not in seen:
            out.append(c)
            seen.add(c)
    return out


# ----------------------------
# Mapping logic: exact -> token-based -> rule-based
# ----------------------------

@dataclass
class MatchResult:
    record: OntologyRecord
    method: str               # "exact" | "token" | "rule"
    matched_syn: str          # normalized synonym key that matched (or derived key)
    depth: int                # record preferred depth


def generate_variants(raw: str) -> list[str]:
    """
    Generate normalized variants for token-based matching:
    - raw itself normalized
    - swap order for two-part A/B -> B/A
    - split tokens and rejoin
    """
    variants = []
    n = normalize_label(raw)
    if n:
        variants.append(n)
    # swap A/B
    if "/" in n:
        parts = n.split("/")
        if len(parts) == 2:
            variants.append(f"{parts[1]}/{parts[0]}")
    # also try compressing repeated tokens
    # e.g. "line/cr1/zenon" keep as-is; already captured.
    # Additional: try removing root prefix duplication
    return list(dict.fromkeys([v for v in variants if v]))


def map_with_edta(
    candidates: list[str],
    syn2recs: dict[str, list[OntologyRecord]],
    records_all: list[OntologyRecord],
) -> tuple[OntologyRecord | None, list[MatchResult], str]:
    """
    Try to map candidate tokens to an EDTA OntologyRecord.
    Returns:
      best_record (or None),
      all_matches (may be >1),
      status: "mapped" | "unmapped" | "ambiguous"
    """

    matches: list[MatchResult] = []

    # 1) Exact match (normalized candidate directly exists as synonym key)
    for raw in candidates:
        for v in generate_variants(raw):
            if v in syn2recs:
                for rec in syn2recs[v]:
                    matches.append(MatchResult(rec, "exact", v, rec.preferred_depth))

    # 2) Token-based: split candidate into sub-tokens and try to match common patterns
    if not matches:
        for raw in candidates:
            n = normalize_label(raw)
            if not n:
                continue
            # try subpaths (e.g., LINE/CR1-Zenon -> LINE/CR1)
            parts = n.split("/")
            # generate progressively shorter prefixes
            for k in range(len(parts), 0, -1):
                sub = "/".join(parts[:k])
                if sub in syn2recs:
                    for rec in syn2recs[sub]:
                        matches.append(MatchResult(rec, "token", sub, rec.preferred_depth))
            # also try single tokens
            for tok in re.split(r"[\/]+", n):
                if tok and tok in syn2recs:
                    for rec in syn2recs[tok]:
                        matches.append(MatchResult(rec, "token", tok, rec.preferred_depth))

    # 3) Rule-based / fuzzy (small curated rules -> derive a key -> lookup)
    if not matches:
        derived_keys = rule_based_keys(candidates)
        for key in derived_keys:
            nk = normalize_label(key)
            if nk in syn2recs:
                for rec in syn2recs[nk]:
                    matches.append(MatchResult(rec, "rule", nk, rec.preferred_depth))

    if not matches:
        return None, [], "unmapped"

    # tie-breaker: method priority + depth + stability
    method_rank = {"exact": 3, "token": 2, "rule": 1}

    # If matches hit multiple distinct records with same score, mark ambiguous.
    # We'll still pick a best, but log ambiguity.
    def score(m: MatchResult):
        # Depth first: prefer more specific (deeper) ontology records.
        # Then method: exact > token > rule within the same depth.
        # Then canonical length: longer canonical names = more specific records.
        return (m.depth, method_rank[m.method], len(m.record.canonical))

    matches_sorted = sorted(matches, key=score, reverse=True)
    best = matches_sorted[0]

    # Determine ambiguity: more than one distinct canonical with same top score
    top_score = score(best)
    top_recs = []
    seen_can = set()
    for m in matches_sorted:
        if score(m) != top_score:
            break
        if m.record.canonical not in seen_can:
            top_recs.append(m.record)
            seen_can.add(m.record.canonical)

    status = "mapped"
    if len(top_recs) > 1:
        status = "ambiguous"

    return best.record, matches_sorted, status


def rule_based_keys(candidates: list[str]) -> list[str]:
    """
    Map common TE keywords to EDTA-style path labels.
    These keys will be normalized and looked up in syn2recs.
    Keep rules compact and high-precision.
    """
    c_join = " ".join(candidates).lower()

    rules = [
        (r"\bgypsy\b", "LTR/Gypsy"),
        (r"\bcopia\b", "LTR/Copia"),
        (r"\bbel\b", "LTR/BEL"),
        (r"\berv\b", "LTR/ERV"),
        (r"\bmariner\b|\btc1\b", "Mariner/Tc1"),   # ontology: Tc1/Mariner synonym
        (r"\bhat\b", "DNA/hAT"),                    # ontology: DNA/hAT synonym
        (r"\bcacta\b", "DNA/CACTA"),                 # ontology: DNA/CACTA synonym
        (r"\bmutator\b|\bmule\b", "MuDR"),           # ontology: MuDR synonym
        (r"\bpiggybac\b", "piggyBac"),               # ontology: piggyBac synonym
        (r"\bpif\b", "DNA/PIF"),                     # ontology: DNA/PIF synonym
        (r"\bharbinger\b", "Harbinger"),              # ontology: Harbinger synonym
        (r"\bhelitron\b", "Helitron"),
        (r"\bcr1\b", "LINE/CR1"),
        (r"\br1\b", "LINE/R1"),                      # was missing
        (r"\brte\b", "LINE/RTE"),
        (r"\bjockey\b", "LINE/Jockey"),
        (r"\bpenelope\b", "Penelope"),               # ontology: Penelope synonym
        (r"\bsine\b", "SINE"),
        (r"\bline\b", "LINE"),
        (r"\bltr\b", "LTR"),
        (r"\btir\b", "TIR"),
    ]
    keys = []
    for pat, out in rules:
        if re.search(pat, c_join):
            keys.append(out)
    # de-dup
    return list(dict.fromkeys(keys))


# ----------------------------
# Rule cascade: A -> B -> C -> D
# ----------------------------

def _extract_keywords(header: str, rep_id: str, kw_list: list[str]) -> list[str]:
    """Extract TE keywords from header text and ID using boundary + substring matching."""
    candidates: list[str] = []
    low = header.lower()
    for kw in kw_list:
        if re.search(rf"(?<![a-z]){re.escape(kw)}(?![a-z])", low):
            candidates.append(kw)
    # Substring search on ID catches embedded keywords (ATLINE->line, RTEX->rte)
    id_low = rep_id.lower()
    for kw in kw_list:
        if kw in id_low and kw not in candidates:
            candidates.append(kw)
    return candidates


def map_by_rules(
    header: str,
    syn2recs: dict[str, list[OntologyRecord]],
    records_all: list[OntologyRecord],
) -> tuple[OntologyRecord | None, list[MatchResult], str, list[str]]:
    """
    Apply classification rules A -> B -> C -> D in cascade.
    Each rule extracts candidates and attempts mapping against the ontology.
    The first rule that produces a successful mapping wins.

    Rule A: Path-like tokens (DNA/hAT, LTR/Gypsy, LINE/CR1, Unknown/...)
    Rule B: Second header token if it looks like X/Y (e.g. Mariner/Tc1)
    Rule C: TE family keywords (gypsy, copia, bel, ...) then superclass (ltr, line, ...)
    Rule D: Unmapped -> Unknown
    """
    toks = header.strip().split()
    if not toks:
        return None, [], "unmapped", []

    rep_id = toks[0]
    rest = header[len(rep_id):].strip()

    # ---- Rule A: path-like tokens from FULL header ----
    candidates_a = [m.group(0) for m in RULE_A_RE.finditer(header)]
    # Also handle standalone "Unknown" as TE classification
    if not candidates_a:
        rest_toks = rest.split()
        if rest_toks and rest_toks[0].lower() == "unknown":
            candidates_a.append("Unknown")
    if candidates_a:
        rec, matches, status = map_with_edta(candidates_a, syn2recs, records_all)
        if rec is not None:
            return rec, matches, status, candidates_a

    # ---- Rule B: second token if it looks like X/Y ----
    candidates_b = []
    if len(toks) >= 2:
        t2 = toks[1]
        if "/" in t2 and re.match(r"^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+$", t2):
            candidates_b.append(t2)
    if candidates_b:
        rec, matches, status = map_with_edta(candidates_b, syn2recs, records_all)
        if rec is not None:
            return rec, matches, status, candidates_b

    # ---- Rule C: keyword search in full header + ID ----
    # Try family-level keywords first (more specific), then superclass keywords.
    family_kws = [
        "gypsy", "copia", "bel", "erv", "cacta", "mutator", "mule",
        "mariner", "tc1", "hat", "piggybac", "pif", "harbinger",
        "helitron", "cr1", "r1", "jockey", "rte", "penelope",
    ]
    superclass_kws = ["sine", "line", "ltr", "tir"]

    for kw_list in (family_kws, superclass_kws):
        candidates_c = _extract_keywords(header, rep_id, kw_list)
        if candidates_c:
            rec, matches, status = map_with_edta(candidates_c, syn2recs, records_all)
            if rec is not None:
                return rec, matches, status, candidates_c

    # ---- Rule D: nothing matched ----
    return None, [], "unmapped", []


# ----------------------------
# Main pipeline
# ----------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edta_ontology", required=True, help="EDTA TE_Sequence_Ontology.txt")
    ap.add_argument("--repbase_fasta", required=True, help="Repbase FASTA (.fa/.fasta/.gz)")
    ap.add_argument("--repbase_embl", required=True, help="Repbase EMBL (.embl or .tar/.tar.gz)")
    ap.add_argument("--out_prefix", required=True, help="Output prefix for files")

    ap.add_argument("--id_mode", choices=["original", "sequential"], default="original",
                    help="ID in output header: original Repbase ID or sequential TE000001...")
    ap.add_argument("--id_prefix", default="TE", help="Prefix for sequential IDs")
    ap.add_argument("--min_len", type=int, default=1, help="Drop sequences shorter than this length (after cleaning)")
    ap.add_argument("--max_noncanonical_frac", type=float, default=1.0,
                    help="(Optional) Drop if fraction of non-ACGTN before cleaning > this. Set <1 to enable.")
    ap.add_argument("--wrap", type=int, default=60, help="FASTA line width")
    ap.add_argument("--drop_unmapped", action="store_true", help="Drop unmapped sequences instead of labeling as Unknown")
    args = ap.parse_args()

    # 1) Load EDTA ontology
    print("[1/6] Loading EDTA ontology...", file=sys.stderr)
    syn2recs, records_all = parse_edta_ontology(args.edta_ontology)
    print(f"  Loaded {len(records_all)} ontology records; {len(syn2recs)} normalized synonym keys.", file=sys.stderr)

    # 2) First pass FASTA: collect Repbase IDs we need for EMBL species lookup
    print("[2/6] Scanning Repbase FASTA to collect IDs...", file=sys.stderr)
    wanted_ids = set()
    total_raw = 0
    for header, _seq in fasta_iter(args.repbase_fasta):
        rep_id, _raw, _sp = extract_id_rawlabel_species(header)
        wanted_ids.add(rep_id)
        total_raw += 1
    print(f"  Found {total_raw} FASTA records; unique IDs: {len(wanted_ids)}.", file=sys.stderr)

    # 3) Parse EMBL to build species map (ID -> Species_ID)
    print("[3/6] Parsing EMBL to extract Species_ID (OS lines)...", file=sys.stderr)
    id2species = parse_embl_species_map(args.repbase_embl, wanted_ids=wanted_ids)
    print(f"  Species map entries: {len(id2species)} (matched to FASTA IDs).", file=sys.stderr)

    # 4) Second pass FASTA: mapping + output
    out_fa = args.out_prefix + ".create.fa"
    out_map = args.out_prefix + ".map.tsv"
    out_unmapped = args.out_prefix + ".unmapped.tsv"
    out_amb = args.out_prefix + ".ambiguous.tsv"

    print("[4/6] Mapping and writing outputs...", file=sys.stderr)

    mapped_count = 0
    kept_count = 0
    amb_count = 0
    lengths = []

    class_counter = Counter()
    unmapped_counter = Counter()
    unmapped_example = {}
    amb_example = {}

    with open(out_fa, "w", encoding="utf-8") as f_fa, \
         open(out_map, "w", encoding="utf-8") as f_map, \
         open(out_unmapped, "w", encoding="utf-8") as f_unm, \
         open(out_amb, "w", encoding="utf-8") as f_amb:

        # headers
        f_map.write("\t".join([
            "NewID", "OldID", "Species_ID", "RawSpecies(header)", "RawLabel(bestguess)",
            "Candidates", "Mapped_TE_type", "Mapped_Canonical", "SO_ID", "MatchStatus",
            "BestMethod", "SeqLen"
        ]) + "\n")
        f_unm.write("\t".join(["RawToken", "Count", "ExampleHeader"]) + "\n")
        f_amb.write("\t".join(["OldID", "ExampleHeader", "TopMatches(canonical|preferred_label|method|matched_syn)"]) + "\n")

        seq_index = 0

        for header, seq_raw in fasta_iter(args.repbase_fasta):
            seq_index += 1
            old_id, raw_label_guess, raw_species_header = extract_id_rawlabel_species(header)

            # Clean sequence
            seq_clean = clean_sequence(seq_raw, keep_acgtn_only=True)
            if len(seq_clean) < args.min_len:
                continue

            # Optional noncanonical fraction filter (before cleaning)
            if args.max_noncanonical_frac < 1.0:
                seq_up = seq_raw.strip().upper()
                if seq_up:
                    noncanon = sum(1 for ch in seq_up if ch not in "ACGTN")
                    frac = noncanon / len(seq_up)
                    if frac > args.max_noncanonical_frac:
                        continue

            # Build Species_ID from EMBL map first, else from header
            species_id = id2species.get(old_id, "")
            if not species_id or species_id == "UnknownSpecies":
                species_id = safe_species_id(raw_species_header) if raw_species_header else "UnknownSpecies"

            # Map to EDTA using rules A -> B -> C -> D cascade
            best_rec, all_matches, status, candidates = map_by_rules(
                header, syn2recs, records_all
            )

            mapped_te_type = "Unknown"
            mapped_canonical = ""
            so_id = ""
            best_method = ""

            if best_rec is not None:
                mapped_te_type = best_rec.preferred_label
                mapped_canonical = best_rec.canonical
                so_id = best_rec.so_id
                # find the first match method for that best record in matches list
                for m in all_matches:
                    if m.record.canonical == best_rec.canonical:
                        best_method = m.method
                        break

            # Decide new ID
            if args.id_mode == "original":
                new_id = sanitize_id(old_id)
            else:
                new_id = f"{args.id_prefix}{kept_count+1:07d}"

            # Handle unmapped / ambiguous
            if status == "unmapped":
                # Record unmapped tokens for stats: use candidates as raw tokens
                for c in candidates:
                    unmapped_counter[c] += 1
                    if c not in unmapped_example:
                        unmapped_example[c] = header
                if args.drop_unmapped:
                    continue
            elif status == "ambiguous":
                amb_count += 1
                if old_id not in amb_example:
                    top_items = []
                    # keep top few matches for inspection
                    for m in all_matches[:10]:
                        top_items.append(f"{m.record.canonical}|{m.record.preferred_label}|{m.method}|{m.matched_syn}")
                    amb_example[old_id] = (header, ";".join(top_items))

            # Write FASTA (CREATE schema)
            # Must be ID|TE_type|Species_ID
            f_fa.write(f">{new_id}|{mapped_te_type}|{species_id}\n")
            f_fa.write(wrap_seq(seq_clean, width=args.wrap) + "\n")

            # Write map row
            f_map.write("\t".join([
                new_id,
                old_id,
                species_id,
                raw_species_header if raw_species_header else "",
                raw_label_guess if raw_label_guess else "",
                ",".join(candidates),
                mapped_te_type,
                mapped_canonical,
                so_id,
                status,
                best_method,
                str(len(seq_clean)),
            ]) + "\n")

            kept_count += 1
            lengths.append(len(seq_clean))

            if status != "unmapped":
                mapped_count += 1
                class_counter[mapped_te_type] += 1

        # dump unmapped.tsv (top 50)
        for tok, cnt in unmapped_counter.most_common(50):
            f_unm.write("\t".join([tok, str(cnt), unmapped_example.get(tok, "")]) + "\n")

        # dump ambiguous.tsv
        for oid, (hdr, top) in list(amb_example.items()):
            f_amb.write("\t".join([oid, hdr, top]) + "\n")

    # 5) Print stats
    print("[5/6] Summary statistics", file=sys.stderr)
    total = kept_count
    if total == 0:
        print("  No sequences written. Check filters / inputs.", file=sys.stderr)
        return

    map_rate = mapped_count / total
    lmin = min(lengths) if lengths else 0
    lmed = int(median(lengths)) if lengths else 0
    lmax = max(lengths) if lengths else 0

    print(f"  Output FASTA records: {total}", file=sys.stderr)
    print(f"  Mapped (non-unmapped) : {mapped_count} ({map_rate:.4f})", file=sys.stderr)
    print(f"  Ambiguous top-score mappings: {amb_count}", file=sys.stderr)
    print(f"  Lengths (bp): min={lmin}, median={lmed}, max={lmax}", file=sys.stderr)

    print("\n  Top 20 EDTA TE_type counts:", file=sys.stderr)
    for lab, cnt in class_counter.most_common(20):
        print(f"    {lab}\t{cnt}", file=sys.stderr)

    print("\n  Top 50 unmapped raw tokens (count + example saved to .unmapped.tsv):", file=sys.stderr)
    for tok, cnt in unmapped_counter.most_common(10):
        ex = unmapped_example.get(tok, "")[:120] + ("..." if len(unmapped_example.get(tok, "")) > 120 else "")
        print(f"    {tok}\t{cnt}\t{ex}", file=sys.stderr)

    print(f"\n[6/6] Done.\n  FASTA: {out_fa}\n  MAP  : {out_map}\n  UNMAP: {out_unmapped}\n  AMB  : {out_amb}", file=sys.stderr)


if __name__ == "__main__":
    main()
