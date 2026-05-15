# =========================================
# Hierarchy-aware box/node definitions
# Each node:
#   - parent: its parent node name (or None)
#   - children: list of child node names (optional, for convenience)
#   - score: deeper = larger (you can tune later)
#   - tokens: ONLY for matchable nodes (usually leaf or mid-level you want to classify into)
# =========================================

NODES = {
    # -------- Level 1 --------
    "repetitive_element": {
        "parent": None,
        "children": ["tandem_repeat", "rDNA and NOR", "TE", "organelle_DNA"],
        "score": 0,
        "tokens": [],
    },

    # -------- Level 2 --------
    "tandem_repeat": {
        "parent": "repetitive_element",
        "children": ["satellite_DNA"],
        "score": 10,
        "tokens": ["tandem", "sat"],
    },
    "rDNA and NOR": {
        "parent": "repetitive_element",
        "children": ["rRNA_gene", "rDNA_intergenic_spacer_element", "cytosolic_2S_rRNA", "cytosolic_5S_rRNA", "cytosolic_5_8S_rRNA", "cytosolic_16S_rRNA", "cytosolic_18S_rRNA", "cytosolic_23S_rRNA", "cytosolic_25S_rRNA", "cytosolic_28S_rRNA"],
        "score": 10,
        "tokens": [],
    },
    "TE": {
        "parent": "repetitive_element",
        "children": ["classI", "classII"],
        "score": 10,
        "tokens": [],
    },
    "organelle_DNA": {
        "parent": "repetitive_element",
        "children": ["chloroplast_DNA"],
        "score": 10,
        "tokens": [],
    },

    # -------- Level 3 --------
    "satellite_DNA": {
        "parent": "tandem_repeat",
        "children": ["centromeric_repeat", "knob", "telomeric_repeat", "subtelomere", "low_complexity", "mitochondrial_DNA"], #low_complexity and mitochondrial_DNA?
        "score": 20,
        "tokens": ["satellite"],
    },
    "chloroplast_DNA": {
        "parent": "organelle_DNA",
        "children": [],
        "score": 20,
        "tokens": ["chloroplast", "plastid"],
    },
    "rRNA_gene": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 20,
        "tokens": ["rRNA_gene", "rRNA", "45s"],
    },
    "rDNA_intergenic_spacer_element": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 20,
        "tokens": ["spacer", "igs"],
    },
    "cytosolic_2S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["2s"],
    },
    "cytosolic_5S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["5s"],
    },
    "cytosolic_5_8S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["8s"],
    },
    "cytosolic_16S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["16s"],
    },
    "cytosolic_18S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["18s"],
    },
    "cytosolic_23S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["23s"],
    },
    "cytosolic_25S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["25s"],
    },
    "cytosolic_28S_rRNA": {
        "parent": "rDNA and NOR",
        "children": [],
        "score": 22,
        "tokens": ["28s"],
    },
    "classI": {
        "parent": "TE",
        "children": ["LTR_retrotransposon", "nonLTR retrotransposons"],
        "score": 20,
        "tokens": [],
    },
    "classII": {
        "parent": "TE",
        "children": ["TIR TE", "nonTIR retrotransposons"],
        "score": 20,
        "tokens": [ "DNAtrans", "DNA" ],
    },

    # -------- Level 4 --------
    "LTR_retrotransposon": {
        "parent": "classI",
        "children": [
            "Gypsy_LTR_retrotransposon",
            "Copia_LTR_retrotransposon",
            "Bel_Pao_LTR_retrotransposon",
            "Retrovirus_LTR_retrotransposon",
            "Endogenous_Retrovirus_LTR_retrotransposon",
            "TRIM",
            "LARD",
            "RR_tract",
            "primer_binding_site",
            "long_terminal_repeat",  # 这三个是结构性？參不参与分类
        ],
        "score": 30,
        # 如果你想让“只命中 LTR”也能归到这个大类，可以加 token，比如 ["ltr"]
        "tokens": ["LTR"],
    },
    "nonLTR retrotransposons": {
        "parent": "classI",
        "children": ["LINE_element", "SINE_element", "penelope_retrotransposon"],
        "score": 30,
        "tokens": ["non_ltr", "nonltr"],
    },
    "TIR TE": {
        "parent": "classII",
        "children": ["terminal_inverted_repeat_element", "MITE", "CACTA_TIR_transposon", "hAT_TIR_transposon", "Mutator_TIR_transposon", "PIF_Harbinger_TIR_transposon", "Tc1_Mariner_TIR_transposon", "P_TIR_transposon", "piggyBac_TIR_transposon", "polinton", "Transib_TIR_transposon", "Merlin_TIR_transposon", "terminal_inverted_repeat", "kolobok" ],
        "score": 30,
        "tokens": [],
    },
    "nonTIR retrotransposons": {
        "parent": "classII",
        "children": ["Crypton_YR_transposon ", "helitron"],
        "score": 30,
        "tokens": [],
    },
    "centromeric_repeat": {
        "parent": "satellite_DNA",
        "children": [],
        "score": 30,
        "tokens": ["cent", "centc"],
    },
    "knob": {
        "parent": "satellite_DNA",
        "children": [],
        "score": 30,
        "tokens": ["knob"],
    },
    "telomeric_repeat": {
        "parent": "satellite_DNA",
        "children": [],
        "score": 30,
        "tokens": ["telomer"],
    },
    "subtelomere": {
        "parent": "satellite_DNA",
        "children": [],
        "score": 30,
        "tokens": ["subtelomer"],
    },
    "low_complexity": {
        "parent": "satellite_DNA",
        "children": [],
        "score": 30,
        "tokens": ["simple_repeat", "low_complexity"],
    },
    "mitochondrial_DNA": {
        "parent": "satellite_DNA",
        "children": [],
        "score": 30,
        "tokens": ["mitochondri"],
    },


    # --------------------------------- Level 5 --------
    "Gypsy_LTR_retrotransposon": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 40,
        "tokens": [
            "ty3", "rlg", "crm", "gypsy", "neptune", "troyka"
        ],
    },
    "Copia_LTR_retrotransposon": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 40,
        "tokens": [
            "copia", "rlc", "ty1", "daphne"
        ],
    },
    "Bel_Pao_LTR_retrotransposon": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 40,
        "tokens": [
            "rlb", "bel",
        ],
    },
    "Retrovirus_LTR_retrotransposon": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 40,
        "tokens": [
            "virus", "rlr"
        ],
    },
    "Endogenous_Retrovirus_LTR_retrotransposon": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 45,
        "tokens": [
            "endo", "erv", "rle", "foamy", "lenti"
        ],
    },
    "TRIM": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 45,
        "tokens": [
            "trim"
        ],
    },
    "LARD": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 45,
        "tokens": [
            "lard",
        ],
    },
    "RR_tract": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 45,
        "tokens": [
            "tract",
        ],
    },
    "primer_binding_site": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 45,
        "tokens": [
            "primer", "pbs"
        ],
    },
    "long_terminal_repeat": {
        "parent": "LTR_retrotransposon",
        "children": [],
        "score": 45,
        "tokens": [],
    },
    "terminal_inverted_repeat_element": {
        "parent": "TIR TE",
        "children": [],
        "score": 41,
        "tokens": [
            "DTX",#这里需要检查
        ],
    },
    "MITE": {
        "parent": "TIR TE",
        "children": [],
        "score": 41,
        "tokens": [
            "mite"
        ],
    },
    "CACTA_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "cact", "dtc", "spm", "cmc"
        ],
    },
    "Kolobok": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "kolobok",
        ],
    },
    "hAT_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "hat", "dta", "acds"# 需要检查
        ],
    },
    "Mutator_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "mule", "dtm", "mutator", "mudr"
        ],
    },
    "PIF_Harbinger_TIR_transposo": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "dth", "tourist", "harbinger", "pif"
        ],
    },
    "Tc1_Mariner_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "mariner", "mle", "tcmar", "stow", "dtt"
        ],
    },
    "P_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "p_tir","dtp", "dnap", "tirp", "p_elem"
        ],
    },
    "piggyBac_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "pig", "dtb"
        ],
    },
    "polinton": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "polinton", "maverick"
        ],
    },
    "Transib_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 41,
        "tokens": [
            "dtr", "transib"
        ],
    },
    "Merlin_TIR_transposon": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "dte", "merlin"
        ],
    },
    "terminal_inverted_repeat": {
        "parent": "TIR TE",
        "children": [],
        "score": 45,
        "tokens": [
            "terminalinverted"
        ],
    },
    "Crypton_YR_transposon": {
        "parent": "nonTIR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "crypton", "dyc"
        ],
    },
    "helitron": {
        "parent": "nonTIR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "helitron"
        ],
    },
    "LINE_element": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 41,
        "tokens": [
            "line", "CR1", "Tad1", "Academ", "tx1", "l2"
        ],
    },
    "SINE_element": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 41,
        "tokens": [
            "sine"
        ],
    },
# -------- Level 6 ------------------------------------------

    "R2_LINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "r2"
        ],
    },
    "Jockey_LINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "jockey"
        ],
    },
    "L1_LINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "l1", "line1"
        ],
    },
    "I_LINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "iline", "nimb"
        ],
    },
    "RTE_LINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "rte", "rit"
        ],
    },
    "5S_SINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "5s", "rss"
        ],
    },
    "7SL_SINE_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "7sl", "rsl"
        ],
    },
    "YR_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "yr"
        ],
    },"Ngaro_YR_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "ryn", "ngaro"
        ],
    },"DIRS_YR_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "ryd", "dirs"
        ],
    },"Viper_YR_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "viper", "ryv"
        ],
    },"Penelope_retrotransposon": {
        "parent": "nonLTR retrotransposons",
        "children": [],
        "score": 45,
        "tokens": [
            "penelope", "pene", "rpp", "ple"
        ],
    },

}
