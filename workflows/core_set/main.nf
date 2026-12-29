nextflow.enable.dsl=2

/*
 * Core Set Pipeline
 *
 * Chooses the subset of the corpus the paper recommends, and writes down why.
 *
 * One stage. The rule is a conjunction over the per-dataset verdicts of
 * dataset_audit and the joint QC-feature scores of joint_checks: a dataset
 * belongs in the set when no check flagged it Fail *and* the QC-feature
 * baseline, a model over the four per-sequence probe checks' features together,
 * stays below 0.80. It lives in its own pipeline because joint_checks already
 * reads dataset_audit's audit/dataset_level_summary.csv, so selecting inside
 * dataset_audit would make the two depend on each other. Here every arrow points
 * one way:
 *
 *     dataset_qc -> dataset_audit -> joint_checks -> core_set
 *
 * Nothing here reads a sequence file or writes outside its own run directory.
 * Every number it uses was computed upstream and is quoted, not recomputed.
 */

include { SELECT_CORE_SET } from './modules/select_core_set'

workflow {

    main:
        log.info """\
            CORE SET PIPELINE
            =================
            audit_results_dir       : ${params.audit_results_dir}
            qc_results_dir          : ${params.qc_results_dir}
            corpus_arm_results_dir : ${params.corpus_arm_results_dir}
            results_dir             : ${params.results_dir}
            reference_split         : ${params.reference_split}
            core_set_size           : ${params.core_set_size}
            max probe AUROC         : ${params.core_set_max_probe_auroc}
            max joint AUROC         : ${params.core_set_max_joint_auroc}
            """
            .stripIndent()

        // The four tables the rule is a function of, checked here rather than one
        // process later with a stack trace. Each names the pipeline that writes it:
        // a missing one always means "that step has not run yet".
        def required = [
            [
                "${params.audit_results_dir}/audit/dataset_level_summary.csv",
                "dataset_audit - the per-dataset verdicts and the strongest single " +
                "probe. Run workflows/dataset_audit, or point --audit_results_dir at " +
                "a run that has."
            ],
            [
                "${params.qc_results_dir}/combined_classes_results.csv",
                "dataset_qc - the class checks per dataset and split. The audit " +
                "summarises these on the reference split alone and the rule is over " +
                "every split, so the long table is read directly rather than taken " +
                "from the rollup."
            ],
            [
                "${params.qc_results_dir}/combined_splits_results.csv",
                "dataset_qc - the between-split overlap checks."
            ],
            [
                "${params.corpus_arm_results_dir}/tables/baseline_results.csv",
                "the corpus arm - the joint QC-feature model's held-out AUROC, which is " +
                "the last gate. No table dataset_audit writes can answer it: each of " +
                "the ten checks reads one feature, and the question is what they do " +
                "together. Run workflows/joint_checks first."
            ],
        ]

        def missing = required.findAll { entry -> !file(entry[0]).exists() }
        if (missing) {
            error(
                "Cannot select a Core Set: ${missing.size()} of ${required.size()} " +
                "required tables are absent.\n\n" +
                missing.collect { entry -> "  ${entry[0]}\n    from ${entry[1]}" }.join("\n\n") +
                "\n\nThe order is dataset_qc, dataset_audit, joint_checks, then this " +
                "pipeline; REPRODUCE.md steps 4 to 7."
            )
        }

        def dataset_summary = file("${params.audit_results_dir}/audit/dataset_level_summary.csv")
        def combined_classes = file("${params.qc_results_dir}/combined_classes_results.csv")
        def combined_splits = file("${params.qc_results_dir}/combined_splits_results.csv")
        def joint_baseline = file("${params.corpus_arm_results_dir}/tables/baseline_results.csv")

        // Staged as inputs rather than left to bin/-on-PATH, so that editing one
        // invalidates the task cache: a staged file's content is part of the task
        // hash and a path string is not. check_names.py is a link into common/bin,
        // not a copy, so this pipeline and dataset_audit cannot come to spell a
        // check differently.
        select_script_ch      = channel.value(file("${workflow.projectDir}/bin/select_core_set.py"))
        check_names_script_ch = channel.value(file("${workflow.projectDir}/bin/check_names.py"))

        core_set = SELECT_CORE_SET(
            dataset_summary,
            combined_classes,
            combined_splits,
            joint_baseline,
            params.core_set_size,
            params.core_set_max_per_collection,
            params.core_set_max_probe_auroc,
            params.core_set_max_joint_auroc,
            params.reference_split,
            select_script_ch,
            check_names_script_ch
        )

    publish:
        core_set_tables  = core_set.tables
        core_set_summary = core_set.summary
}

output {
    // SELECT_CORE_SET emits these already prefixed with `core_set/`, and a publish
    // path is a prefix on top of the emitted relative path - naming the directory
    // again here would nest it. The prefix is kept: `core_set/core_set.csv` is the
    // path REPRODUCE.md and common/bin/build_core_set_table.py read.
    core_set_tables {
        path '.'
        mode 'copy'
    }
    core_set_summary {
        path '.'
        mode 'copy'
    }
}
