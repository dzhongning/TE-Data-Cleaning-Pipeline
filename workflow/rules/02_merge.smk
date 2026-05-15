"""
Stage 2: Merge TEsorter results from all databases per source using priority rules.
"""

rule merge_tesorter:
    input:
        tsvs = expand(
            "results/01_tesorter/{{source}}_{db}.cls.tsv",
            db=config["tesorter_dbs"],
        ),
    output:
        tsv = "results/02_merged/{source}_merged.cls.tsv",
    params:
        db_names = " ".join(config["tesorter_dbs"]),
    log: "logs/02_merge/{source}.log"
    shell:
        """
        python scripts/merge_tesorter_results.py \
            --inputs   {input.tsvs} \
            --db-names {params.db_names} \
            --output   {output.tsv} \
            > {log} 2>&1
        """
