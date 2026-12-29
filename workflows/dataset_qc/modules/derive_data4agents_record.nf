/*
 * The data4agents Zenodo record: the run's tables and archives without the test
 * splits (see bin/derive_data4agents_record.py). Inputs are staged into run/ with a
 * results directory's layout, so the script runs as it does by hand and its output
 * cannot collide with the same-named tables it reads.
 */
process DERIVE_DATA4AGENTS_RECORD {
    tag "data4agents"
    conda "${projectDir}/envs/utils-env.yml"

    input:
        path splits_table, stageAs: 'run/*'
        path classes_table, stageAs: 'run/*'
        path classes_table_full, stageAs: 'run/*'
        path archives, stageAs: 'run/zenodo/*'
        path derive_script

    output:
        path 'data4agents', type: 'dir', emit: record

    script:
    """
    python ${derive_script} run --out data4agents
    """
}
