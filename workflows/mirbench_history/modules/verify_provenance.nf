process VERIFY_PROVENANCE {
    tag "verify_provenance"
    conda "${projectDir}/../dataset_audit/envs/audit-env.yml"

    input:
        path biased_dir
        path v101_dir
        path sources_json
        path verify_script

    output:
        path "provenance.txt", emit: report

    // No errorStrategy override: a failed assertion stops the run before
    // run_qc.sh spends compute. The report is printed before it is written, so
    // it still reaches .command.out on failure.
    script:
    """
    python ${verify_script} . --report provenance.txt
    """
}
