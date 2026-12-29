process COMBINE_CLASSES_RESULTS {
    tag "combine_all"
    conda "${projectDir}/envs/utils-env.yml"

    input:
        val metadata_list
        path combine_script
        path combine_common_module

    output:
        path "combined_classes_results.csv", emit: combined
        path "combined_classes_results_full.csv", emit: combined_full

    script:
    """
    cat > results_manifest.tsv <<EOF
csv_file\tcollection\tdataset_name\tsplit
${metadata_list.join('\n')}
EOF

    # combine_common is an input so editing it re-runs this task; Python imports it
    # from the checkout's bin/ (see ../../../common/bin/README.md).

    python ${combine_script} combined_classes_results.csv results_manifest.tsv
    """
}
