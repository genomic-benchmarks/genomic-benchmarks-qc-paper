process ANALYZE_AUDIT {
    tag "analyze_audit"
    conda "${projectDir}/envs/audit-env.yml"

    input:
        path combined_csv
        path combined_splits_csv
        path annotation_files
        val reference_split
        path summary_script
        path overview_script
        path flag_table_script
        path style_module
        path items_module
        path check_names_module
        path defect_sizes_script
        path pair_reuse_script
        val dataset_dir

    output:
        path "audit/*.csv", emit: tables
        path "audit/audit_summary.txt", emit: summary
        path "*.png", emit: plots
        path "*.pdf", emit: plots_pdf

    script:
    """
    # The helper modules are inputs only so that editing one re-runs this task;
    # Python imports them through the bin/ symlinks. See common/bin/README.md.

    python ${summary_script} \\
        ${combined_csv} \\
        ${combined_splits_csv} \\
        audit \\
        --annotations ${annotation_files} \\
        --reference-split ${reference_split}

    # The only two commands that open sequence files.
    python ${defect_sizes_script} \\
        ${combined_csv} \\
        ${dataset_dir} \\
        audit/defect_sizes.csv \\
        --reference-split ${reference_split} \\
        --duplication-rates audit/duplication_rates.csv

    python ${pair_reuse_script} \\
        ${combined_csv} \\
        ${dataset_dir} \\
        audit/paired_sequence_reuse.csv \\
        --reference-split ${reference_split} \\
        --shifted-copies audit/shifted_copies.csv

    python ${overview_script} audit .

    # Into audit/, so the `tables` channel publishes it with the other tables.
    python ${flag_table_script} audit audit
    """
}
