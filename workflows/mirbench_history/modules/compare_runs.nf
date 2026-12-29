process COMPARE_RUNS {
    tag "before_after"
    conda "${projectDir}/../dataset_audit/envs/audit-env.yml"

    input:
        val before_run
        val after_run
        path compare_script
        // Not used by name: compare_runs.py imports these from dataset_audit/bin/
        // by its own path. Staged so an edit invalidates -resume.
        path style_module
        path items_module
        path check_names_module
        // The same for verify_provenance.py, which compare_runs.py imports from
        // its own bin/.
        path provenance_module

    // Patterns: the figure number in the stem comes from manuscript_items.py.
    output:
        path "figure_*_mirbench_history.png", emit: figure_png
        path "figure_*_mirbench_history.pdf", emit: figure_pdf
        path "figure_*_mirbench_history.csv", emit: table
        path "reports", emit: reports

    // Runs are values, not staged paths: staging the corpus-wide run would copy
    // its whole tree into the task. The script reads both from the filesystem.
    script:
    """
    python ${compare_script} ${before_run} ${after_run} .
    """
}
