process PARSE_METADATA {
    tag "$collection"
    conda "${projectDir}/envs/utils-env.yml"

    input:
        val collection
        val dataset_dir
        val max_labels
        path parse_script
    
    output:
        path "${collection}_metadata.tsv", emit: dataset_info
    
    script:
    """
    ${parse_script} ${collection} ${dataset_dir} ${max_labels}
    """
}
