"""
Stage 1: Run TEsorter on each source FASTA × each database.
"""

rule run_tesorter:
    input:
        fasta = lambda wc: config["sources"][wc.source]["fasta"],
    output:
        tsv = "results/01_tesorter/{source}_{db}.cls.tsv",
    params:
        workdir = "results/01_tesorter/{source}_{db}_workdir",
        db      = "{db}",
    threads: config["tesorter"]["threads"]
    log:     "logs/01_tesorter/{source}_{db}.log"
    shell:
        """
        TEsorter {input.fasta} -db {params.db} -p {threads} -o {params.workdir} \
            > {log} 2>&1
        mv {params.workdir}/*.cls.tsv {output.tsv}
        """
