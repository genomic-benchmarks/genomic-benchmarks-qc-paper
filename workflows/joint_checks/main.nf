nextflow.enable.dsl=2

/*
 * The QC-feature baseline: what do the features of the audit's probe checks
 * recover together?
 *
 * dataset_qc and dataset_audit read each check on its own, so neither can answer
 * this: fit one gradient-boosted model per dataset over the features of the four
 * probe checks that read the whole sequence - length, GC, and mono- and
 * dinucleotide frequency - and score it on each held-out split. All 92 datasets
 * that define a training split.
 *
 * It is its own pipeline because the audit is cheap and re-runnable and has to
 * stay that way, and because the arm joins the audit's dataset_level_summary.csv
 * onto its own results, which inside dataset_audit would be a cycle. The chain is
 * dataset_qc -> dataset_audit -> joint_checks -> core_set, REPRODUCE.md steps
 * 4-7, and each pipeline refuses to start until the one before it has run.
 *
 * Two things read it: the Core Set's fifth gate, which admits a dataset only
 * where corpus_arm/tables/baseline_results.csv stays strictly below 0.80 on every
 * held-out split, and published_scores and Table 2, which set the baseline beside
 * GENEB's mean-pooled embeddings and score it on the Core Set. The arm needs no
 * GPU, which is what lets a gate depend on it.
 *
 * Nothing here writes to dataset_qc, dataset_audit or datasets. Pointing
 * --qc_results_dir at an unpacked Zenodo archive refits the whole arm without
 * rerunning any QC.
 */

include { BUILD_INDEX; TRAIN_CORPUS_MODEL; COLLECT_CORPUS_ARM } from './modules/corpus_arm'

workflow {

    main:
        log.info """\
            JOINT QC-FEATURE MODEL
            ======================
            qc_results_dir    : ${params.qc_results_dir}
            audit_results_dir : ${params.audit_results_dir}
            dataset_dir       : ${params.dataset_dir}
            results_dir       : ${params.results_dir}
            held-out split    : ${params.held_out_split}
            corpus arm        : 92 datasets, without the per-position blocks
            """
            .stripIndent()

        // Fail here rather than two processes later: the whole arm is a function
        // of these two published tables plus the curated sequences.
        def audit_summary = file("${params.audit_results_dir}/audit/dataset_level_summary.csv")
        def classes_full  = file("${params.qc_results_dir}/combined_classes_results_full.csv")

        [audit_summary, classes_full].each { table ->
            if (!table.exists()) {
                error(
                    "Required input table not found: ${table}\n" +
                    "--qc_results_dir must point at a dataset_qc results directory (or an " +
                    "unpacked archive of one), and --audit_results_dir at a dataset_audit one."
                )
            }
        }

        // Staged as inputs rather than left to Nextflow's bin/-on-PATH: a staged
        // script is part of the task's hash, so editing it invalidates the cache.
        // With bin/ merely on PATH, an edited script silently reuses the old
        // result.
        index_script_ch   = channel.value(file("${workflow.projectDir}/bin/build_index.py"))
        corpus_script_ch  = channel.value(file("${workflow.projectDir}/bin/train_baseline.py"))
        collect_script_ch = channel.value(file("${workflow.projectDir}/bin/collect_results.py"))

        // `qc_features.py` is the audit's feature set, staged with every task that
        // touches it so no two can hold different definitions of "the feature".
        corpus_helpers_ch = channel.value([
            file("${workflow.projectDir}/bin/gb_data.py"),
            file("${workflow.projectDir}/bin/qc_features.py"),
            file("${workflow.projectDir}/bin/metrics.py"),
        ])

        // ---- One model per dataset, on all 92 ----------------------------

        planned = BUILD_INDEX(params.dataset_dir, index_script_ch, corpus_helpers_ch)

        // `quote` because a dataset with two held-out splits writes them as one
        // quoted field, and without it the comma shifts every later column: its
        // size_class arrives as a number and the largest dataset gets the small
        // class's resources.
        corpus_ch = planned.index
            .splitCsv(header: true, quote: '"')
            .map { row -> tuple(row.collection, row.dataset_name, row.size_class) }

        corpus_models = TRAIN_CORPUS_MODEL(
            corpus_ch,
            params.dataset_dir,
            classes_full,
            corpus_script_ch,
            corpus_helpers_ch
        )

        corpus = COLLECT_CORPUS_ARM(
            corpus_models.metrics.collect(),
            corpus_models.manifest.collect(),
            planned.index,
            audit_summary,
            collect_script_ch,
            corpus_helpers_ch
        )

    publish:
        corpus_index            = planned.index
        corpus_excluded         = planned.excluded
        corpus_manifests        = corpus_models.manifest
        corpus_predictions      = corpus_models.predictions
        corpus_tables           = corpus.tables
        corpus_report           = corpus.report
}

output {
    // Two conventions, differing in where the directory name comes from. A process
    // whose outputs can be named exactly emits bare filenames and the directory is
    // named here. The collect step's tables are emitted already carrying their
    // directory, so the path here names only its parent; naming it twice nests the
    // result (tables/tables/).
    corpus_index            { path 'corpus_arm/index';                   mode 'copy' }
    corpus_excluded         { path 'corpus_arm/index';                   mode 'copy' }
    corpus_manifests        { path 'corpus_arm/models';                  mode 'copy' }
    corpus_predictions      { path 'corpus_arm/predictions';             mode 'copy' }
    corpus_tables           { path 'corpus_arm';                         mode 'copy' }
    corpus_report           { path 'corpus_arm';                         mode 'copy' }
}
