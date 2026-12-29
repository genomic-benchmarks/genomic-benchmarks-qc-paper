process PARSE_ANNOTATIONS {
    tag "$collection"
    conda "${projectDir}/envs/audit-env.yml"

    input:
        val collection
        val dataset_dir
        path annotate_script

    output:
        path "${collection}_annotations.tsv", emit: annotations

    script:
    """
    ${annotate_script} ${collection} ${dataset_dir}
    """
}
