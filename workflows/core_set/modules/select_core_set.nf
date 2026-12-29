/*
 * The Core Set stage.
 *
 * `conda` names dataset_audit's environment file rather than a copy of the same
 * pins: this stage reads tables with the same pandas and numpy as the audit.
 *
 * `joint_baseline` is `corpus_arm/tables/baseline_results.csv` from a joint_checks
 * run, and this pipeline requires it - main.nf refuses to start without it. The
 * selection script does not: run by hand with no `--joint-baseline`, it selects on
 * the ten checks read one feature at a time and says so on the face of every file
 * it writes.
 *
 * It is staged as a `path` and not passed as a `val`: a staged file's content is
 * part of the task hash, a path string is not, and it decides membership here, so
 * a `-resume` that kept a Core Set selected against superseded joint scores would
 * be a wrong answer with a right provenance.
 */
process SELECT_CORE_SET {
    tag "core_set"
    conda "${projectDir}/../dataset_audit/envs/audit-env.yml"

    input:
        path dataset_summary
        path combined_csv
        path combined_splits_csv
        path joint_baseline
        val target_size
        val max_per_collection
        val max_probe_auroc
        val max_joint_auroc
        val reference_split
        path select_script
        path check_names_module

    output:
        path "core_set/*.csv", emit: tables
        path "core_set/core_set_summary.txt", emit: summary

    script:
    """
    # The helper modules are inputs so that editing one re-runs this task. Python
    # imports them from beside the script in bin/, where symlinks into common/bin/
    # put the same files; see ../../../common/bin/README.md.

    python ${select_script} \\
        ${dataset_summary} \\
        ${combined_csv} \\
        ${combined_splits_csv} \\
        core_set \\
        --joint-baseline ${joint_baseline} \\
        --target-size ${target_size} \\
        --max-per-collection ${max_per_collection} \\
        --max-probe-auroc ${max_probe_auroc} \\
        --max-joint-auroc ${max_joint_auroc} \\
        --reference-split ${reference_split}
    """
}
