nextflow.enable.dsl=2

/*
 * Supplementary Analyses Pipeline: three studies that test a default of
 * genomic-benchmarks-qc, each against criteria stated before any result is read
 * (see README.md).
 *
 *   threshold_sensitivity  Supplementary Figure 2. Re-decides the flags of
 *                          dataset_audit's per-dataset table; re-runs no check.
 *   size_floor             Supplementary Figure 4. Simulates, and prices the floor
 *                          on dataset_qc's class reports.
 *   leakage_identity       Section 2.2.4. Rescans the variable UTRs of the six
 *                          mRNABench reporter libraries under --datasets_dir, beside
 *                          dataset_qc's combined split table.
 *
 * --qc_results_dir must be a full dataset_qc run: the Zenodo record lacks datasets/.
 */

include { EXTRACT_DATASET_SCALE } from './modules/dataset_scale'
include { SIMULATE_SIZE_FLOOR; PLOT_SIZE_FLOOR } from './modules/size_floor'
include { BUILD_THRESHOLD_GRID; PLOT_THRESHOLD_SENSITIVITY } from './modules/threshold_sensitivity'
include { CUT_REPORTER_UTRS; SCAN_REPORTER_UTRS; SUMMARISE_REPORTER_SCANS } from './modules/leakage_identity'

workflow {

    main:
        log.info """\
            SUPPLEMENTARY ANALYSES PIPELINE
            ===============================
            qc_results_dir    : ${params.qc_results_dir}
            audit_results_dir : ${params.audit_results_dir}
            datasets_dir      : ${params.datasets_dir}
            results_dir       : ${params.results_dir}
            """
            .stripIndent()

        // Fail here rather than three processes later with a stack trace.
        def dataset_summary = file("${params.audit_results_dir}/audit/dataset_level_summary.csv")
        if (!dataset_summary.exists()) {
            error(
                "Required audit table not found: ${dataset_summary}\n" +
                "--audit_results_dir must point at a dataset_audit results directory " +
                "holding audit/dataset_level_summary.csv."
            )
        }

        // Class sizes and length spreads are only in the class reports under datasets/.
        def qc_reports = file("${params.qc_results_dir}/datasets")
        if (!qc_reports.exists()) {
            error(
                "No datasets/ under ${params.qc_results_dir}\n" +
                "--qc_results_dir must point at a full dataset_qc results directory whose " +
                "datasets/ subtree holds the per-comparison class reports. The Zenodo " +
                "record is not one: it carries the combined tables and the reports " +
                "renamed for readers, not datasets/.\n" +
                "workflows/dataset_qc/bin/check_results_contract.py names everything a QC " +
                "run promises its readers, and says which of it a given directory has:\n" +
                "  python3 workflows/dataset_qc/bin/check_results_contract.py ${params.qc_results_dir}"
            )
        }

        def datasets_dir = file(params.datasets_dir)
        if (!file("${params.datasets_dir}/mRNABench").exists()) {
            error(
                "Curated split files not found under: ${params.datasets_dir}\n" +
                "--datasets_dir must point at the datasets/ directory the curation " +
                "notebooks write, holding mRNABench/."
            )
        }

        extract_script_ch    = channel.value(file("${workflow.projectDir}/bin/extract_dataset_scale.py"))
        verify_script_ch     = channel.value(file("${workflow.projectDir}/bin/verify_scoring_equivalence.py"))
        simulate_floor_ch    = channel.value(file("${workflow.projectDir}/bin/simulate_size_floor.py"))
        plot_floor_ch        = channel.value(file("${workflow.projectDir}/bin/plot_size_floor.py"))
        grid_script_ch       = channel.value(file("${workflow.projectDir}/bin/build_threshold_grid.py"))
        plot_ts_ch           = channel.value(file("${workflow.projectDir}/bin/plot_threshold_sensitivity.py"))
        cut_utrs_ch          = channel.value(file("${workflow.projectDir}/bin/cut_reporter_utrs.py"))
        sum_reporter_ch      = channel.value(file("${workflow.projectDir}/bin/summarise_reporter_scans.py"))
        rules_module_ch      = channel.value(file("${workflow.projectDir}/bin/scoring_rules.py"))
        compat_module_ch     = channel.value(file("${workflow.projectDir}/bin/gbqc_compat.py"))
        // Shared figure style; bin/audit_style.py is a symlink to common/bin/.
        style_module_ch      = channel.value(file("${workflow.projectDir}/bin/audit_style.py"))
        // Display-item registry (figure stems); also a symlink to common/bin/.
        items_module_ch      = channel.value(file("${workflow.projectDir}/bin/manuscript_items.py"))

        // Audited class sizes, against which the floor study prices the floor.
        scale = EXTRACT_DATASET_SCALE(
            params.qc_results_dir,
            extract_script_ch
        )

        // The floor study, on the shipped scorers and floor. The check of the
        // closed-form per-position scorer runs in the same process.
        size_floor = SIMULATE_SIZE_FLOOR(
            scale.scale,
            verify_script_ch,
            simulate_floor_ch,
            rules_module_ch,
            compat_module_ch
        )

        size_floor_figure = PLOT_SIZE_FLOOR(
            size_floor.null_rates.mix(size_floor.detection, size_floor.position,
                                      size_floor.sweep).collect(),
            scale.scale,
            plot_floor_ch,
            style_module_ch,
            items_module_ch
        )

        // The threshold study: re-decides published flags, simulates nothing.
        threshold = BUILD_THRESHOLD_GRID(
            dataset_summary,
            grid_script_ch
        )

        threshold_figure = PLOT_THRESHOLD_SENSITIVITY(
            threshold.tables,
            plot_ts_ch,
            style_module_ch,
            items_module_ch
        )

        // The reporter libraries, cut to their variable UTR and scanned again. UTR
        // files are <dataset>_<split>.csv; each held-out split is paired with its
        // own dataset's training split.
        reporter_utrs = CUT_REPORTER_UTRS(
            datasets_dir,
            cut_utrs_ch
        )

        utr_files = reporter_utrs.utrs.flatten().map { f ->
            def at = f.baseName.lastIndexOf('_')
            [f.baseName.substring(0, at), f.baseName.substring(at + 1), f]
        }
        utr_train = utr_files.filter { r -> r[1] == 'train' }.map { r -> [r[0], r[2]] }
        utr_held_out = utr_files.filter { r -> r[1] != 'train' }

        utr_scans = SCAN_REPORTER_UTRS(
            utr_held_out.combine(utr_train, by: 0),
            params.mmseqs_version,
            params.mmseqs_sha256
        )

        reporter_summary = SUMMARISE_REPORTER_SCANS(
            reporter_utrs.table,
            utr_scans.report.collect(),
            params.qc_results_dir,
            sum_reporter_ch
        )

    publish:
        dataset_scale         = scale.scale
        size_floor_tables     = size_floor.null_rates.mix(size_floor.detection,
                                                          size_floor.position,
                                                          size_floor.sweep,
                                                          size_floor_figure.table)
        threshold_tables      = threshold.tables
        leakage_tables        = reporter_summary.table.mix(utr_scans.report, utr_scans.log)
        plots_png             = size_floor_figure.plots.mix(threshold_figure.plots)
        plots_pdf             = size_floor_figure.plots_pdf.mix(threshold_figure.plots_pdf)
}

output {
    // Only EXTRACT_DATASET_SCALE emits a bare filename; the rest already carry
    // their directory, which a publish path would nest.
    dataset_scale {
        path "size_floor"
        mode 'copy'
    }
    size_floor_tables {
        path '.'
        mode 'copy'
    }
    threshold_tables {
        path '.'
        mode 'copy'
    }
    leakage_tables {
        path '.'
        mode 'copy'
    }
    plots_png {
        path '.'
        mode 'copy'
    }
    plots_pdf {
        path '.'
        mode 'copy'
    }
}
