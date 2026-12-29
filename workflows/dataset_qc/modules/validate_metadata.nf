process VALIDATE_METADATA {
    tag "$collection"
    conda "${projectDir}/envs/utils-env.yml"

    input:
        val collection
        val dataset_dir
        path schema_file
        path validate_script

    output:
        path("${collection}_metadata_validation.flag"), emit: validation_flag, optional: true
        path "${collection}_metadata_validation.txt", emit: validation_reports

    script:
    def metadata_path = "${dataset_dir}/${collection}/${collection}_metadata.json"

    """
    ${validate_script} \
        --metadata ${metadata_path} \
        --schema ${schema_file} \
        --collection ${collection} \
        --report ${collection}_metadata_validation.txt \
        --status-file ${collection}_metadata_validation.flag \
        --no-fail
    """
}