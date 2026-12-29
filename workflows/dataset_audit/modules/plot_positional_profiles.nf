process PLOT_POSITIONAL_PROFILES {
    tag "positional_profiles"
    conda "${projectDir}/envs/audit-env.yml"

    input:
        path combined_csv
        path combined_full_csv
        path annotation_files
        val reference_split
        path profiles_script
        path style_module
        path items_module

    output:
        path "*.png", emit: plots
        path "*.pdf", emit: plots_pdf

    script:
    """
    # The helper modules are inputs only so that editing one re-runs this task;
    # Python imports them through the bin/ symlinks. See common/bin/README.md.

    python ${profiles_script} \\
        ${combined_csv} \\
        ${combined_full_csv} \\
        . \\
        --annotations ${annotation_files} \\
        --reference-split ${reference_split}
    """
}
