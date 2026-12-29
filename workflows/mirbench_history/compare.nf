nextflow.enable.dsl=2

/*
 * miRBench History Pipeline - draw the comparison
 *
 *     ./run_comparison.sh [before_run] [after_run]
 *
 * Reads two published dataset_qc runs and draws Figure 4. Measures nothing, so
 * every check in either column comes from the same pipeline, pinned gb-qc
 * build and QC window. A separate entry point rather than a stage of main.nf:
 * it takes seconds and is re-run whenever the drawing changes, and Nextflow's
 * strict syntax refuses -entry.
 */

include { COMPARE_RUNS } from './modules/compare_runs'

workflow {

    main:
        log.info """\
            MIRBENCH HISTORY - COMPARISON
            ==============================
            before_run  : ${params.before_run}
            after_run   : ${params.after_run}
            results_dir : ${params.results_dir}
            """
            .stripIndent()

        compare_script_ch     = channel.value(file("${workflow.projectDir}/bin/compare_runs.py"))
        style_module_ch       = channel.value(file("${workflow.projectDir}/../dataset_audit/bin/audit_style.py"))
        items_module_ch       = channel.value(file("${workflow.projectDir}/../dataset_audit/bin/manuscript_items.py"))
        check_names_module_ch = channel.value(file("${workflow.projectDir}/../dataset_audit/bin/check_names.py"))
        provenance_module_ch  = channel.value(file("${workflow.projectDir}/bin/verify_provenance.py"))

        compared = COMPARE_RUNS(
            params.before_run,
            params.after_run,
            compare_script_ch,
            style_module_ch,
            items_module_ch,
            check_names_module_ch,
            provenance_module_ch
        )

    publish:
        figure_png = compared.figure_png
        figure_pdf = compared.figure_pdf
        table      = compared.table
        reports    = compared.reports
}

output {
    // At the top of the run directory: manuscript_items.py names
    // runs/mirbench_history/published/figure_4_mirbench_history.png.
    figure_png {
        path '.'
        mode 'copy'
    }
    figure_pdf {
        path '.'
        mode 'copy'
    }
    table {
        path '.'
        mode 'copy'
    }
    reports {
        path '.'
        mode 'copy'
    }
}
