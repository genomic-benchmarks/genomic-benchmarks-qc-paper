process BUILD_THRESHOLD_GRID {
    tag "threshold_sensitivity"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        path dataset_summary
        path sensitivity_script

    output:
        path "threshold_sensitivity/*.csv", emit: tables

    script:
    """
    python ${sensitivity_script} ${dataset_summary} threshold_sensitivity
    """
}

process PLOT_THRESHOLD_SENSITIVITY {
    tag "threshold_sensitivity"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        path tables
        path plot_script
        path style_module
        path items_module

    output:
        path "plots/*.png", emit: plots
        path "plots/*.pdf", emit: plots_pdf

    script:
    """
    mkdir -p threshold_sensitivity plots
    cp ${tables} threshold_sensitivity/

    # audit_style and manuscript_items are inputs so that editing either re-runs
    # this task; Python imports them through the bin/ symlinks into common/bin/.
    python ${plot_script} threshold_sensitivity plots
    """
}
