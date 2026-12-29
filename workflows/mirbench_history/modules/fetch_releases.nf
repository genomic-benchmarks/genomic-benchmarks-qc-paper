process FETCH_RELEASES {
    tag "manakov2022_history"
    conda "${projectDir}/../dataset_audit/envs/audit-env.yml"

    // Fetched once, then reused: both releases are pinned and checksummed.
    // Declared as the two release directories, not raw_dir, so a fresh clone
    // (raw/sources.json is tracked, the directories are not) still fetches.
    //
    // storeDir only checks that these directories exist, not which files
    // RELEASES in fetch_release.py lists. After editing RELEASES, delete both
    // release directories under raw_dir: the script re-fetches every release,
    // and storeDir fails ("File exists") if one is still there.
    storeDir params.raw_dir

    input:
        path fetch_script

    output:
        path "manakov2022_biased", emit: biased
        path "manakov2022_1.0.1", emit: v101
        path "sources.json", emit: sources

    script:
    """
    python ${fetch_script} .
    """
}
