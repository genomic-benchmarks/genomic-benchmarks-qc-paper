process GENERATE_SYNTHETIC_DATASETS {
    tag "$dataset_id"
    label 'generate'
    conda "${projectDir}/envs/qc_runtime_env.yml"

    // A run-independent store: each dataset is a pure function of its seed, and
    // storeDir skips one already stored, with or without -resume, so a fresh work
    // directory (as other resources need) does not rebuild all 108. The seed is in
    // the key because it derives from params.seed and the grid order. An edited
    // generator is not detected: delete the store by hand.
    storeDir { "${projectDir}/../../.synthetic_cache/${dataset_id}_seed${seed}${workflow.stubRun ? '_stub' : ''}" }

    // The CSVs are not published: tens of GB, determined by the manifest's seed.
    publishDir { "${params.results_dir}/synthetic/${dataset_id}" }, mode: 'copy',
        overwrite: true, pattern: '{manifest.json,generation.log,generation_runtime.tsv}'

    input:
        tuple val(dataset_id), val(sequence_length), val(sequence_count), val(replicate),
            val(train_fraction), val(class_balance), val(seed)

    output:
        tuple val(dataset_id), val(sequence_length), val(sequence_count), val(replicate),
            val(train_fraction), val(class_balance), val(seed),
            path('dataset.csv'), path('train.csv'), path('test.csv'), path('manifest.json'),
            emit: dataset_bundle
        path 'generation_runtime.tsv', emit: runtime
        path 'generation.log', emit: log

    script:
    """
    python ${workflow.projectDir}/bin/generate_synthetic_runtime_datasets.py \\
        --dataset-id ${dataset_id} \\
        --sequence-length ${sequence_length} \\
        --sequence-count ${sequence_count} \\
        --replicate ${replicate} \\
        --train-fraction ${train_fraction} \\
        --class-balance ${class_balance} \\
        --seed ${seed} \\
        --dataset-csv dataset.csv \\
        --train-csv train.csv \\
        --test-csv test.csv \\
        --manifest-json manifest.json \\
        --runtime-tsv generation_runtime.tsv \\
        --log-file generation.log
    """

    stub:
    """
    cat > dataset.csv <<'EOF'
sample_id,sequence,label
stub_00001,ACGT,0
stub_00002,TGCA,1
EOF

    cp dataset.csv train.csv
    cp dataset.csv test.csv

    cat > manifest.json <<'EOF'
{
  "dataset_id": "stub",
  "sequence_length": 4,
  "sequence_count": 2,
  "replicate": 1,
  "train_fraction": 0.5,
  "class_balance": 0.5,
  "seed": 1,
  "positive_count": 1,
  "negative_count": 1,
  "train_count": 1,
  "test_count": 1
}
EOF

    cat > generation_runtime.tsv <<'EOF'
tool	dataset_id	sequence_length	sequence_count	replicate	runtime_seconds	status
generate-datasets	stub	4	2	1	0.001	0
EOF

    cat > generation.log <<'EOF'
stub generation
EOF
    """
}
