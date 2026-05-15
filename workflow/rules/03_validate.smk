"""
Stage 3: Cross-validate TEsorter results with the text box classifier.
Produces one TSV per concordance category (agree / disagree / text_unknown / ...).
"""

def _id_map_arg(wc):
    id_map = config["sources"][wc.source].get("id_map")
    return f"--id-map {id_map}" if id_map else ""


rule validate_tesorter:
    input:
        tsv    = "results/02_merged/{source}_merged.cls.tsv",
        id_map = lambda wc: (
            [config["sources"][wc.source]["id_map"]]
            if config["sources"][wc.source].get("id_map") else []
        ),
    output:
        # prefix = os.path.splitext(basename(input.tsv))[0]
        #        = "{source}_merged.cls"   (only the trailing .tsv is stripped)
        agree    = "results/03_validate/{source}/{source}_merged.cls_agree.tsv",
        disagree = "results/03_validate/{source}/{source}_merged.cls_disagree.tsv",
        unknown  = "results/03_validate/{source}/{source}_merged.cls_text_unknown.tsv",
        non_te   = "results/03_validate/{source}/{source}_merged.cls_non_te_by_text.tsv",
        ts_unk   = "results/03_validate/{source}/{source}_merged.cls_tesorter_unknown.tsv",
        both_unk = "results/03_validate/{source}/{source}_merged.cls_both_unknown.tsv",
    params:
        split_dir  = "results/03_validate/{source}",
        id_map_arg = _id_map_arg,
    log: "logs/03_validate/{source}.log"
    shell:
        """
        python box_classifier/validate_tesorter.py \
            {input.tsv} \
            --mode tsv \
            {params.id_map_arg} \
            --split-dir {params.split_dir} \
            > {log} 2>&1
        """
