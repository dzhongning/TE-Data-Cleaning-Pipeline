"""
Stage 4: Build CREATE-format training FASTA from validated TEsorter results.
"""

rule prepare_training_fasta:
    input:
        agree   = "results/03_validate/{source}/{source}_merged.cls_agree.tsv",
        unknown = "results/03_validate/{source}/{source}_merged.cls_text_unknown.tsv",
        fasta   = lambda wc: config["sources"][wc.source]["fasta"],
    output:
        fa = "results/04_training/{source}_create.fa",
    params:
        fmt = lambda wc: config["sources"][wc.source]["fmt"],
    log: "logs/04_prepare/{source}.log"
    shell:
        """
        python scripts/prepare_create_training.py \
            --agree     {input.agree} \
            --unknown   {input.unknown} \
            --fasta     {input.fasta} \
            --fasta-fmt {params.fmt} \
            -o          {output.fa} \
            > {log} 2>&1
        """


rule combine_training_fastas:
    input:
        fas = expand("results/04_training/{source}_create.fa", source=config["sources"]),
    output:
        fa = "results/04_training/combined_create.fa",
    shell:
        "cat {input.fas} > {output.fa}"


rule prepare_test_fasta:
    input:
        tsv   = config["test"]["tsv"],
        fasta = config["test"]["fasta"],
    output:
        fa = "results/05_eval/test.fasta",
    log: "logs/05_eval/prepare_test.log"
    shell:
        """
        python scripts/prepare_test_fasta.py \
            --tsv   {input.tsv} \
            --fasta {input.fasta} \
            -o      {output.fa} \
            > {log} 2>&1
        """
