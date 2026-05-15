"""
Stage 5: Evaluate trained CREATE models on the test set and plot results.
"""

def _model_k_args(wc):
    ks = config["evaluate"].get("model_k", [])
    return ("--model-k " + " ".join(ks)) if ks else ""


def _train_reports_arg(wc):
    d = config["evaluate"].get("train_reports")
    return f"--train-reports {d}" if d else ""


rule evaluate_create:
    input:
        fasta     = "results/05_eval/test.fasta",
        model_dir = directory(config["evaluate"]["model_dir"]),
    output:
        metrics  = "results/05_eval/per_class_metrics.tsv",
        hier     = "results/05_eval/hierarchical_metrics.tsv",
        preds    = "results/05_eval/predictions.tsv",
    params:
        outdir          = "results/05_eval",
        seq_len         = config["evaluate"]["seq_len"],
        prob_thr        = config["evaluate"]["prob_thr"],
        model_k_args    = _model_k_args,
        train_rpts_arg  = _train_reports_arg,
    log: "logs/05_eval/evaluate.log"
    shell:
        """
        python scripts/evaluate_create.py \
            -i  {input.fasta} \
            -d  {input.model_dir} \
            -o  {params.outdir} \
            -l  {params.seq_len} \
            -p  {params.prob_thr} \
            {params.model_k_args} \
            {params.train_rpts_arg} \
            > {log} 2>&1
        """


rule plot_results:
    # NOTE: plot_training_results.py currently uses hardcoded per-model training
    # metrics from pred_reports/.  Wire it to the evaluation output as a trigger
    # so figures are regenerated whenever evaluation results change.
    input:
        metrics = "results/05_eval/per_class_metrics.tsv",
    output:
        fig1 = "figures/fig1_overall_f1.png",
        fig2 = "figures/fig2_per_class_metrics.png",
        fig3 = "figures/fig3_f1_heatmap.png",
        fig4 = "figures/fig4_support.png",
    log: "logs/05_eval/plot.log"
    shell:
        "python scripts/plot_training_results.py > {log} 2>&1"
