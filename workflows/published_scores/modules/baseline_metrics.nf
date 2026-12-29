/*
 * The baseline's test MCC, the metric GENEB reports, from the corpus arm's
 * archived predictions. Runs in joint_checks' environment, so the AUROC checked
 * against baseline_results.csv is recomputed with the corpus arm's scikit-learn
 * pin and the two pipelines share one built environment.
 */
process BASELINE_METRICS {
    tag "baseline_metrics"
    conda "${projectDir}/../joint_checks/envs/corpus-arm-env.yml"

    input:
        path predictions_dir
        path baseline_results
        path metrics_script

    output:
        path "baseline_metrics.csv", emit: table

    script:
    """
    python ${metrics_script} ${predictions_dir} ${baseline_results} baseline_metrics.csv
    """
}
