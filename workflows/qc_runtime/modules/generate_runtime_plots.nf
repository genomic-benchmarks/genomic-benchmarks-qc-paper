process GENERATE_RUNTIME_PLOTS {
    tag 'runtime_plots'
    label 'plot'
    conda "${projectDir}/envs/qc_runtime_env.yml"

    publishDir { "${params.results_dir}/plots" }, mode: 'copy', overwrite: true

    input:
        path runtime_files
        path plot_script
        path style_module
        path registry_module

    output:
        path 'combined_runtime_results.csv', emit: combined
        path 'runtime_summary.csv', emit: summary
        path 'failed_runtime_points.csv', emit: failures
        path '*.png', emit: plots
        path '*.pdf', emit: plots_pdf

    script:
    """
    # The style module and the registry are inputs so editing either re-runs this
    # task; Python imports them from the checkout's bin/ (see
    # ../../../common/bin/README.md).

    python ${plot_script} ${runtime_files.join(' ')} .
    """

    stub:
    """
    cat > combined_runtime_results.csv <<'EOF'
tool,dataset_id,sequence_length,sequence_count,replicate,runtime_seconds,status,source_file
evaluate-classes,stub,4,2,1,0.001,0,classes_runtime.tsv
evaluate-splits,stub,4,2,1,0.001,0,splits_runtime.tsv
EOF

    cat > runtime_summary.csv <<'EOF'
tool,sequence_length,sequence_count,n,mean_runtime_seconds,median_runtime_seconds,std_runtime_seconds,min_runtime_seconds,max_runtime_seconds
evaluate-classes,4,2,1,0.001,0.001,0.0,0.001,0.001
evaluate-splits,4,2,1,0.001,0.001,0.0,0.001,0.001
EOF

    cat > failed_runtime_points.csv <<'EOF'
tool,dataset_id,sequence_length,sequence_count,replicate,status
EOF

    touch supplement_figure_1_runtime.png supplement_figure_1_runtime.pdf
    """
}
