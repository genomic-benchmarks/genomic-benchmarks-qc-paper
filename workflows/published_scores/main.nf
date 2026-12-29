nextflow.enable.dsl=2

/*
 * Published Scores Pipeline
 *
 * Sets the 40 models that GENEB scores on 53 corpus datasets beside the audit's
 * flags and the QC-feature baseline, on the same test splits: Section 2.5 and
 * Figure 5.
 *
 *     corpus arm predictions -> BASELINE_METRICS -+-> GENEB_COMPARISON
 *     published_scores.csv -----------------------+
 *
 * BASELINE_METRICS scores the corpus arm's archived held-out predictions in
 * MCC, the metric GENEB reports. It trains nothing: the baseline is the one
 * joint_checks fitted, without per-position features. GENEB_COMPARISON adds
 * GENEB's scores and the audit's flags: a per-dataset table, the two
 * correlations of Section 2.5 and Figure 5.
 *
 *     dataset_qc -> dataset_audit -> joint_checks -> published_scores
 *
 * Reads no sequence file, and writes only to its own run directory.
 */

include { BASELINE_METRICS } from './modules/baseline_metrics'
include { GENEB_COMPARISON } from './modules/geneb_comparison'

workflow {

    main:
        log.info """\
            PUBLISHED SCORES PIPELINE
            =========================
            corpus_arm_results_dir : ${params.corpus_arm_results_dir}
            published_scores       : ${params.published_scores}
            results_dir            : ${params.results_dir}
            """
            .stripIndent()

        // Fail early, naming the step that writes each missing input.
        def required = [
            [
                "${params.corpus_arm_results_dir}/predictions",
                "joint_checks - the corpus arm's held-out predictions, one file per " +
                "dataset. Run workflows/joint_checks, or point --corpus_arm_results_dir " +
                "at a run that has."
            ],
            [
                "${params.corpus_arm_results_dir}/tables/baseline_results.csv",
                "joint_checks - the corpus arm's own scores, which the recomputed " +
                "AUROC must reproduce."
            ],
            [
                "${params.published_scores}",
                "GENEB's published scores. It is tracked beside this file."
            ],
        ]

        def missing = required.findAll { entry -> !file(entry[0]).exists() }
        if (missing) {
            error(
                "Cannot compare: ${missing.size()} of ${required.size()} required inputs " +
                "are absent.\n\n" +
                missing.collect { entry -> "  ${entry[0]}\n    from ${entry[1]}" }.join("\n\n") +
                "\n\nRun joint_checks before this pipeline; see REPRODUCE.md."
            )
        }

        // Staged as inputs, not left on PATH, so an edit invalidates the cache.
        metrics_script_ch = channel.value(file("${workflow.projectDir}/bin/baseline_metrics.py"))
        // Symlinks into common/bin/, where every pipeline gets them.
        geneb_scripts_ch = channel.value([
            file("${workflow.projectDir}/bin/geneb_comparison.py"),
            file("${workflow.projectDir}/bin/plot_geneb.py"),
            file("${workflow.projectDir}/bin/audit_style.py"),
            file("${workflow.projectDir}/bin/manuscript_items.py"),
        ])

        metrics = BASELINE_METRICS(
            file("${params.corpus_arm_results_dir}/predictions", type: 'dir'),
            file("${params.corpus_arm_results_dir}/tables/baseline_results.csv"),
            metrics_script_ch
        )

        geneb = GENEB_COMPARISON(
            file(params.published_scores),
            metrics.table,
            file("${params.corpus_arm_results_dir}/tables/baseline_results.csv"),
            geneb_scripts_ch
        )

    publish:
        baseline_metrics   = metrics.table
        geneb_tables       = geneb.tables
        geneb_summary      = geneb.summary
        geneb_figures      = geneb.figures
}

output {
    baseline_metrics {
        path '.'
        mode 'copy'
    }
    geneb_tables {
        path 'geneb'
        mode 'copy'
    }
    geneb_summary {
        path 'geneb'
        mode 'copy'
    }
    geneb_figures {
        path 'geneb'
        mode 'copy'
    }
}
