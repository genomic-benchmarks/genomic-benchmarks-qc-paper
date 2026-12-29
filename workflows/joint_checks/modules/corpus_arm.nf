/*
 * The QC-feature baseline: one gradient-boosted model per dataset, on all 92
 * datasets that define a training split, over the features of the four probe
 * checks that read the whole sequence - length, GC, and mono- and dinucleotide
 * frequency.
 *
 * CPU-only and about twenty minutes wall clock on a cluster, most of it one
 * dataset (AGO2_eCLIP_Manakov2022), which is what lets the Core Set's joint gate
 * depend on `corpus_arm/tables/baseline_results.csv`.
 *
 * Everything it writes goes under `corpus_arm/`, named in main.nf's `output {}`
 * block rather than by a `publishDir` here.
 *
 * Every script is staged as an explicit input rather than left to Nextflow's
 * bin/-on-PATH: a staged script is part of the task's hash, so editing it
 * invalidates the cache. With bin/ merely on PATH an edited script silently
 * reuses the old result.
 */

process BUILD_INDEX {
    label 'light'
    conda "${projectDir}/envs/corpus-arm-env.yml"

    input:
        val  dataset_dir
        path script
        path helpers

    output:
        path "dataset_index.csv",     emit: index
        path "excluded_datasets.csv", emit: excluded

    script:
    """
    # The helper modules are inputs so that editing one re-runs this task. Python
    # imports them from beside the script in bin/, where a symlink into common/bin/
    # puts gb_data.py; see ../../../common/bin/README.md.

    python ${script} \\
        --dataset-dir ${dataset_dir} \\
        --out-dir . \\
        --max-positions ${params.max_positions} \\
        --max-cells ${params.max_cells} \\
        --use-val-in-train ${params.use_val_in_train ? 1 : 0}
    """
}

/*
 * One model per dataset. The two size classes are the same process body with two
 * resource settings: a single setting would have to ask for the largest dataset's
 * memory on behalf of all ninety-two and queue accordingly.
 */
process TRAIN_CORPUS_MODEL {
    tag "${collection}/${dataset}"
    // Resources per size class rather than a `label`, because a label is static
    // and the class is an input. Escalated on `task.attempt`, so a job whose matrix
    // the index under-estimated gets a second run with room instead of failing the
    // pipeline. The largest pool, AGO2_eCLIP_Manakov2022, took 15 minutes and
    // 12.5 GB in the published run; 24 h leaves room for a fit that runs to the
    // 10,000-round cap, because a retry after a timeout would get no more time.
    cpus   { size_class == 'large' ? 8 : 2 }
    memory { "${(size_class == 'large' ? params.large_memory_gb : params.small_memory_gb) * task.attempt} GB" }
    time   { size_class == 'large' ? '24.h' : '3.h' }
    conda "${projectDir}/envs/corpus-arm-env.yml"

    input:
        tuple val(collection), val(dataset), val(size_class)
        val  dataset_dir
        path qc_full_table
        path script
        path helpers

    output:
        path "*__metrics.csv",     emit: metrics
        path "*__manifest.json",   emit: manifest
        path "*__predictions.csv", emit: predictions

    script:
    """
    python ${script} \\
        --collection '${collection}' \\
        --dataset '${dataset}' \\
        --dataset-dir ${dataset_dir} \\
        --out-dir . \\
        --qc-full-table ${qc_full_table} \\
        --reference-split ${params.reference_split} \\
        --max-positions ${params.max_positions} \\
        --max-cells ${params.max_cells} \\
        --use-val-in-train ${params.use_val_in_train ? 1 : 0} \\
        --validate ${params.validate_features ? 1 : 0} \\
        --refit ${params.refit_on_full_pool ? 1 : 0} \\
        --regression-arm ${params.regression_arm ? 1 : 0} \\
        --n-bootstrap ${params.n_bootstrap} \\
        --nthread ${task.cpus} \\
        --seed ${params.corpus_arm_seed}
    """
}

process COLLECT_CORPUS_ARM {
    label 'light'
    conda "${projectDir}/envs/corpus-arm-env.yml"
    // baseline_results.csv is written into `tables/` and emitted already carrying
    // that directory: an output glob of `*.csv` at the top level would also match
    // the staged input tables and republish them as this stage's own.

    input:
        path metrics,   stageAs: 'in/*'
        path manifests, stageAs: 'in/*'
        path index
        val  audit_summary
        path script
        path helpers

    output:
        path "tables/baseline_results.csv", emit: results
        path "tables/*.csv",                emit: tables
        path "RESULTS.md",                  emit: report

    script:
    def audit = audit_summary ? "--audit-summary ${audit_summary}" : ""
    """
    python ${script} \\
        --metrics-dir in \\
        --index ${index} \\
        ${audit} \\
        --headline-model ${params.headline_model} \\
        --out-dir tables \\
        --report RESULTS.md
    """
}
