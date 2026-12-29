process COMBINE_SPLITS_RESULTS {
    tag "combine_splits"
    conda "${projectDir}/envs/utils-env.yml"

    input:
        val metadata_list
        path combine_script
        path combine_common_module

    output:
        path "combined_splits_results.csv", emit: combined

    script:
    """
    cat > splits_manifest.tsv <<EOF
csv_file\tcollection\tdataset_name\ttrain_split\ttest_split
${metadata_list.join('\n')}
EOF

    # combine_common is an input so editing it re-runs this task; Python imports it
    # from the checkout's bin/ (see ../../../common/bin/README.md).
    python ${combine_script} combined_splits_results.csv splits_manifest.tsv
    """
}
