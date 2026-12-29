process CURATE {
    tag "curate"
    conda "${projectDir}/../dataset_audit/envs/audit-env.yml"

    // Beside the pipeline, not under runs/: the corpus is an input that
    // run_qc.sh and compare.nf read later. Only its metadata is also published
    // to the run directory.
    publishDir params.corpus_dir, mode: 'copy', overwrite: true

    input:
        path biased_dir
        path v101_dir
        path sources_json
        path curate_script
        // Not used by name: curate.py imports curation/utils.py by its own path.
        // Staged so an edit invalidates -resume.
        path utils_module

    output:
        path "miRBench_history/*.csv.gz", emit: corpus
        path "miRBench_history/miRBench_history_metadata.json", emit: metadata

    script:
    """
    python ${curate_script} . .
    """
}
