"""
Reformat zebrep.ref and Dfam zebrafish entries into RepeatMasker format:
  >family#Class/Superfamily

1) zebrep.ref: >name\tRepbaseClass\tSpecies  ->  >name#RMClass/RMSuperfamily
2) dfam_curated.fa: extract Danio rerio entries, convert classification
"""

import re

# ---- Repbase label -> RepeatMasker Class/Superfamily mapping ----
REPBASE_TO_RM = {
    # LTR
    "Gypsy":                    "LTR/Gypsy",
    "Copia":                    "LTR/Copia",
    "BEL":                      "LTR/Pao",
    "DIRS":                     "LTR/DIRS",
    "ERV1":                     "LTR/ERV1",
    "ERV2":                     "LTR/ERVL",
    "Endogenous Retrovirus":    "LTR/ERV",
    "endogenous retrovirus":    "LTR/ERV",
    "LTR Retrotransposon":      "LTR",
    "LTR retrotransposon":      "LTR",
    "LTR":                      "LTR",
    "Neptune":                  "LTR/Gypsy",
    "Daphne":                   "LTR/Copia",
    # LINE
    "L1":                       "LINE/L1",
    "L2":                       "LINE/L2",
    "CR1":                      "LINE/CR1",
    "Rex1":                     "LINE/Rex-Babar",
    "Tx1":                      "LINE/L1-Tx1",
    "RTE":                      "LINE/RTE-BovB",
    "RTEX":                     "LINE/RTE-X",
    "Nimb":                     "LINE/I-Nimb",
    "R2":                       "LINE/R2",
    "Crack":                    "LINE/CR1",
    "Academ":                   "LINE/Academ",
    "Non-LTR Retrotransposon":  "LINE",
    # SINE
    "SINE":                     "SINE",
    "SINE2/tRNA":               "SINE/tRNA",
    "SINE3/5S":                 "SINE/5S",
    "tRNA":                     "SINE/tRNA",
    # DNA
    "hAT":                      "DNA/hAT",
    "Mariner/Tc1":              "DNA/TcMar",
    "EnSpm/CACTA":              "DNA/CMC-EnSpm",
    "MuDR":                     "DNA/MULE-MuDR",
    "piggyBac":                 "DNA/PiggyBac",
    "Harbinger":                "DNA/PIF-Harbinger",
    "Merlin":                   "DNA/Merlin",
    "P":                        "DNA/P",
    "Kolobok":                  "DNA/Kolobok",
    "Polinton":                 "DNA/Maverick",
    "DNA transposon":           "DNA",
    "Crypton":                  "DNA/Crypton",
    "CryptonA":                 "DNA/Crypton-A",
    "CryptonV":                 "DNA/Crypton-V",
    "Dada":                     "DNA/Dada",
    "Ginger1":                  "DNA/Ginger",
    "Hero":                     "DNA/Harbinger",
    "IS3EU":                    "DNA/IS3EU",
    "ISL2EU":                   "DNA/ISL2EU",
    "Sola1":                    "DNA/Sola",
    "Sola2":                    "DNA/Sola",
    "Zator":                    "DNA/Zator",
    "Zisupton":                 "DNA/Zisupton",
    "Proto2":                   "DNA/Proto2",
    # RC
    "Helitron":                 "RC/Helitron",
    # Satellite
    "SAT":                      "Satellite",
    "Satellite":                "Satellite",
    "MSAT":                     "Satellite",
    # Other
    "Transposable Element":     "Unknown",
    "Nonautonomous":            "Unknown",
    "Multicopy gene":           "Other",
    "BHIKHARI_I":               "LTR/Gypsy",
}


def repbase_to_rm(label):
    """Convert Repbase classification label to RepeatMasker Class/Superfamily."""
    label = label.strip()
    if label in REPBASE_TO_RM:
        return REPBASE_TO_RM[label]
    return "Unknown"


def dfam_to_rm(classification):
    """
    Dfam classification is already mostly in Class/Superfamily format
    (e.g. DNA/hAT-Ac, LINE/L1-Tx1, LTR/Gypsy).
    Handle special cases like long descriptions.
    """
    classification = classification.strip()
    # Some Dfam entries have long descriptions instead of path format
    if classification.startswith("Long terminal repeat"):
        return "LTR"
    if classification.startswith("Non-autonomous"):
        return "Unknown"
    # Already in Class/Superfamily format
    if "/" in classification:
        return classification
    # Single-word classes
    if classification in ("DNA", "LINE", "SINE", "LTR", "RC", "Satellite", "Unknown"):
        return classification
    return classification


# ======== Part 1: Reformat zebrep.ref ========
repbase_in = "RepBase30.12.fasta/zebrep.ref"
repbase_out = "zebrep_RM.fa"

total_rep = 0
unmapped_rep = set()

with open(repbase_in) as fin, open(repbase_out, "w") as fout:
    for line in fin:
        if line.startswith(">"):
            total_rep += 1
            parts = line.strip()[1:].split("\t")
            name = parts[0].strip()
            raw_class = parts[1].strip() if len(parts) > 1 else "Unknown"

            rm_class = repbase_to_rm(raw_class)
            if rm_class == "Unknown" and raw_class not in ("Transposable Element", "Nonautonomous", "Unknown", ""):
                unmapped_rep.add(raw_class)

            fout.write(f">{name}#{rm_class}\n")
        else:
            fout.write(line)

print(f"=== Repbase zebrep.ref ===")
print(f"  Total sequences: {total_rep}")
print(f"  Output: {repbase_out}")
if unmapped_rep:
    print(f"  Unmapped labels (-> Unknown): {sorted(unmapped_rep)}")

# ======== Part 2: Extract Dfam Danio rerio ========
dfam_in = "dfam_curated.fa"
dfam_out = "zebrafish_Dfam_RM.fa"

total_dfam = 0
keep = False

with open(dfam_in) as fin, open(dfam_out, "w") as fout:
    for line in fin:
        if line.startswith(">"):
            parts = line.strip()[1:].split("\t")
            name = parts[0].strip()
            classification = parts[1].strip() if len(parts) > 1 else "Unknown"
            species = parts[2].strip() if len(parts) > 2 else ""

            if "Danio rerio" in species or "danio rerio" in species.lower():
                keep = True
                total_dfam += 1
                rm_class = dfam_to_rm(classification)
                fout.write(f">{name}#{rm_class}\n")
            else:
                keep = False
        else:
            if keep:
                fout.write(line)

print(f"\n=== Dfam Danio rerio ===")
print(f"  Total sequences: {total_dfam}")
print(f"  Output: {dfam_out}")
