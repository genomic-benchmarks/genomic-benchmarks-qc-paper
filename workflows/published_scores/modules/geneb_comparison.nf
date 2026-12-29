/*
 * GENEB's 40 models beside the audit and the QC-feature baseline, and Figure 5.
 * Runs in the audit's environment: audit_style.py lays the figure out at
 * printed size, and another matplotlib would measure text differently. The
 * figure is optional because a table with no confirmed GENEB row has nothing
 * to draw.
 */
process GENEB_COMPARISON {
    tag "geneb_comparison"
    conda "${projectDir}/../dataset_audit/envs/audit-env.yml"

    input:
        path published_scores
        path baseline_metrics
        path baseline_results
        path scripts

    output:
        path "geneb_by_*.csv", emit: tables
        path "geneb_summary.txt", emit: summary
        path "figures/*", emit: figures, optional: true

    script:
    """
    python geneb_comparison.py ${published_scores} ${baseline_metrics} ${baseline_results} .
    python plot_geneb.py geneb_by_dataset.csv figures
    """
}
