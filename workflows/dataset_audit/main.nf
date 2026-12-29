nextflow.enable.dsl=2

/*
 * Dataset Audit Pipeline
 *
 * Joins the combined tables of a dataset_qc run (or its Zenodo archive) with
 * per-dataset annotations and writes the audit tables and figures. Never re-runs
 * QC. The Core Set is selected downstream, in workflows/core_set. See README.md.
 */

include { PARSE_ANNOTATIONS } from './modules/parse_annotations'
include { ANALYZE_AUDIT } from './modules/analyze_audit'
include { PLOT_POSITIONAL_PROFILES } from './modules/plot_positional_profiles'

/*
 * params.collections: a list from nextflow.config, or a comma-separated String
 * from `--collections A,B`.
 */
def resolve_collections(value) {
    if (value instanceof CharSequence) {
        return value.toString().split(',').collect { entry -> entry.trim() }.findAll { entry -> entry }
    }
    return value as List
}

workflow {

    main:
        def collections = resolve_collections(params.collections)

        log.info """\
            DATASET AUDIT PIPELINE
            ======================
            qc_results_dir  : ${params.qc_results_dir}
            dataset_dir     : ${params.dataset_dir}
            results_dir     : ${params.results_dir}
            reference_split : ${params.reference_split}
            collections     : ${collections.join(', ')}
            """
            .stripIndent()

        def qc_results = file(params.qc_results_dir)

        // Fail here, not three processes later with a stack trace.
        def combined_classes      = file("${qc_results}/combined_classes_results.csv")
        def combined_classes_full = file("${qc_results}/combined_classes_results_full.csv")
        def combined_splits       = file("${qc_results}/combined_splits_results.csv")

        [combined_classes, combined_classes_full, combined_splits].each { table ->
            if (!table.exists()) {
                error(
                    "Required QC table not found: ${table}\n" +
                    "--qc_results_dir must point at a dataset_qc results directory (or an " +
                    "unpacked archive of one) holding combined_classes_results.csv, " +
                    "combined_classes_results_full.csv and combined_splits_results.csv.\n" +
                    "workflows/dataset_qc/bin/check_results_contract.py names everything " +
                    "this pipeline and the others read out of a QC run, and says which " +
                    "of it a given directory has:\n" +
                    "  python3 workflows/dataset_qc/bin/check_results_contract.py ${qc_results}"
                )
            }
        }

        collection_ch             = channel.fromList(collections)
        annotate_script_ch        = channel.value(file("${workflow.projectDir}/bin/parse_dataset_annotations.py"))
        audit_summary_script_ch   = channel.value(file("${workflow.projectDir}/bin/build_audit_summary.py"))
        defect_sizes_script_ch    = channel.value(file("${workflow.projectDir}/bin/measure_defect_sizes.py"))
        pair_reuse_script_ch      = channel.value(file("${workflow.projectDir}/bin/measure_pair_reuse.py"))
        audit_overview_script_ch  = channel.value(file("${workflow.projectDir}/bin/plot_audit_overview.py"))
        flag_table_script_ch      = channel.value(file("${workflow.projectDir}/bin/build_flag_table.py"))
        audit_profiles_script_ch  = channel.value(file("${workflow.projectDir}/bin/plot_positional_profiles.py"))
        audit_style_script_ch     = channel.value(file("${workflow.projectDir}/bin/audit_style.py"))
        // Figure stems come from the registry, common/bin/manuscript_items.py.
        manuscript_items_ch       = channel.value(file("${workflow.projectDir}/bin/manuscript_items.py"))
        check_names_script_ch     = channel.value(file("${workflow.projectDir}/bin/check_names.py"))

        // Per-dataset annotations (task category, molecular level, size) from the
        // collection metadata; the QC tables do not carry them.
        parsed_annotations = PARSE_ANNOTATIONS(
            collection_ch,
            params.dataset_dir,
            annotate_script_ch
        )

        // Audit tables, the audit overview figure and the flag table.
        audit = ANALYZE_AUDIT(
            combined_classes,
            combined_splits,
            parsed_annotations.annotations.collect(),
            params.reference_split,
            audit_summary_script_ch,
            audit_overview_script_ch,
            flag_table_script_ch,
            audit_style_script_ch,
            manuscript_items_ch,
            check_names_script_ch,
            defect_sizes_script_ch,
            pair_reuse_script_ch,
            params.dataset_dir
        )

        // Profiles come from the full table; the aggregate one carries the flags
        // that decide which datasets get a panel.
        profiles = PLOT_POSITIONAL_PROFILES(
            combined_classes,
            combined_classes_full,
            parsed_annotations.annotations.collect(),
            params.reference_split,
            audit_profiles_script_ch,
            audit_style_script_ch,
            manuscript_items_ch
        )

    publish:
        annotations       = parsed_annotations.annotations
        audit_tables      = audit.tables
        audit_summary     = audit.summary
        audit_plots_png   = audit.plots
        audit_plots_pdf   = audit.plots_pdf
        profile_plots_png = profiles.plots
        profile_plots_pdf = profiles.plots_pdf
}

output {
    annotations {
        path "metadata"
        mode 'copy'
    }
    // Emitted as `audit/<file>`; a publish path is prefixed to that, so "audit"
    // here would give audit/audit/.
    audit_tables {
        path '.'
        mode 'copy'
    }
    audit_summary {
        path '.'
        mode 'copy'
    }
    audit_plots_png {
        path "plots"
        mode 'copy'
    }
    audit_plots_pdf {
        path "plots"
        mode 'copy'
    }
    profile_plots_png {
        path "plots"
        mode 'copy'
    }
    profile_plots_pdf {
        path "plots"
        mode 'copy'
    }
}
