process SIMULATE_SIZE_FLOOR {
    tag "size_floor"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        path scale
        path verify_script
        path simulate_script
        path rules_module
        path compat_module

    output:
        path "size_floor/null_flag_rates.csv", emit: null_rates
        path "size_floor/detection.csv", emit: detection
        path "size_floor/position_scoring.csv", emit: position
        path "size_floor/floor_sweep.csv", emit: sweep

    script:
    """
    # The check of the closed-form scorer runs in this process, so no simulation
    # exists without it. scoring_rules.py and gbqc_compat.py are inputs so that
    # editing either re-runs this task; Python imports them from the checkout's bin/.

    python ${verify_script}

    python ${simulate_script} ${scale} size_floor
    """
}

process PLOT_SIZE_FLOOR {
    tag "size_floor"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        path tables
        path scale
        path plot_script
        path style_module
        path items_module

    output:
        path "size_floor/supplementary_table_size_floor.csv", emit: table
        path "plots/*.png", emit: plots
        path "plots/*.pdf", emit: plots_pdf

    script:
    """
    # Panel c also reads the audited class sizes.
    mkdir -p size_floor plots
    cp ${tables} ${scale} size_floor/

    # audit_style and manuscript_items are inputs so that editing either re-runs
    # this task; Python imports them through the bin/ symlinks into common/bin/.
    python ${plot_script} size_floor plots
    """
}
