process EXTRACT_DATASET_SCALE {
    tag "dataset_scale"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        val qc_results_dir
        path extract_script

    output:
        path "real_dataset_scale.csv", emit: scale

    script:
    """
    python ${extract_script} ${qc_results_dir} real_dataset_scale.csv
    """
}
