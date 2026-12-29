process EVALUATE_SPLITS_RUNTIME {
    tag "$dataset_id"
    label 'evaluate_splits'
    conda "${projectDir}/envs/qc_runtime_env.yml"

    publishDir { "${params.results_dir}/splits/${dataset_id}" }, mode: 'copy', overwrite: true

    input:
        tuple val(dataset_id), val(sequence_length), val(sequence_count), val(replicate),
            val(train_fraction), val(class_balance), val(seed),
            path(dataset_csv), path(train_csv), path(test_csv), path(manifest_json)
        path mmseqs_dir
        val sequence_column
        val similarity_threshold
        val split_memory_limit

    output:
        path 'splits_results', emit: results
        path "${dataset_id}_splits_runtime.tsv", emit: runtime
        path 'splits_command.log', emit: log

    script:
    // Threads bound to the allocation; MMseqs2 would otherwise start up to several
    // hundred on a large node, and runtime would depend on the node.
    def split_threads = task.cpus
    // Time out before Slurm does, as in evaluate_classes_runtime.nf.
    def timeout_seconds = Math.max(60L, (task.time.toSeconds() as long) - 600L)
    """
    export PATH="\$PWD/${mmseqs_dir}/bin:\$PATH"

    mkdir -p splits_results

    # Warm up and measure startup, as in evaluate_classes_runtime.nf.
    gb-qc --help > /dev/null 2>&1 || true

    /usr/bin/time -f "%e" -o startup_seconds.txt gb-qc --help > /dev/null 2>&1 || true
    startup_seconds=\$(tail -n 1 startup_seconds.txt)

    set +e
    /usr/bin/time -f "%e\\t%U\\t%S\\t%M\\t%P" -o splits_time.txt \\
      timeout -k 60 ${timeout_seconds} \\
      gb-qc evaluate-splits \\
        --train-input ${train_csv} \\
        --test-input ${test_csv} \\
        --sequence-column ${sequence_column} \\
        --similarity-threshold ${similarity_threshold} \\
        --split-memory-limit ${split_memory_limit} \\
        --threads ${split_threads} \\
        --out-folder splits_results \\
        --log-level DEBUG \\
        > splits_command.log 2>&1
    status=\$?
    set -e

    IFS=\$'\\t' read -r runtime_seconds user_seconds sys_seconds max_rss_kb cpu_percent \\
      <<< "\$(tail -n 1 splits_time.txt)"
    cpu_percent=\${cpu_percent%\\%}

    runtime_net_seconds=\$(awk -v total="\$runtime_seconds" -v startup="\$startup_seconds" \\
      'BEGIN { net = total - startup; if (net < 0) net = 0; printf "%.2f", net }')

    cpu_model=\$(awk -F': ' '/^model name/ { print \$2; exit }' /proc/cpuinfo | tr -d '\\t')
    : "\${cpu_model:=unknown}"

    printf 'tool\\tdataset_id\\tsequence_length\\tsequence_count\\treplicate\\truntime_seconds\\tstartup_seconds\\truntime_net_seconds\\tuser_seconds\\tsys_seconds\\tmax_rss_kb\\tcpu_percent\\tthreads\\thostname\\tcpu_model\\tstatus\\n' \\
      > ${dataset_id}_splits_runtime.tsv
    printf 'evaluate-splits\\t${dataset_id}\\t${sequence_length}\\t${sequence_count}\\t${replicate}\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t${split_threads}\\t%s\\t%s\\t%s\\n' \\
      "\$runtime_seconds" "\$startup_seconds" "\$runtime_net_seconds" \\
      "\$user_seconds" "\$sys_seconds" "\$max_rss_kb" "\$cpu_percent" \\
      "\$HOSTNAME" "\$cpu_model" "\$status" \\
      >> ${dataset_id}_splits_runtime.tsv

    # MMseqs2's working files (input FASTAs, a search result with full alignment
    # strings) are gigabytes at the top of the grid; dropped after the timed run.
    rm -rf splits_results/split/*/train_vs_test/mmseqs

    if [ "\$status" -ne 0 ]; then
        echo "WARNING: evaluate-splits on ${dataset_id} exited \$status (recorded, not fatal)" >&2
    fi
    exit 0
    """

    stub:
    """
    report_dir=splits_results/split/${sequence_column}/train_vs_test
    mkdir -p "\$report_dir/plots"
    cat > "\$report_dir/gb-qc-report.csv" <<'EOF'
Check,Flag,Percentage of leaked queries,Percentage of leaked targets
Data Leakage,Pass,0.00%,0.00%
EOF
    cat > "\$report_dir/gb-qc-report.html" <<'EOF'
<html><body>stub</body></html>
EOF
    touch "\$report_dir/plots/similarity_histograms.png"
    printf 'tool\\tdataset_id\\tsequence_length\\tsequence_count\\treplicate\\truntime_seconds\\tstartup_seconds\\truntime_net_seconds\\tuser_seconds\\tsys_seconds\\tmax_rss_kb\\tcpu_percent\\tthreads\\thostname\\tcpu_model\\tstatus\\n' \\
      > ${dataset_id}_splits_runtime.tsv
    printf 'evaluate-splits\\tstub\\t4\\t2\\t1\\t0.001\\t0.000\\t0.001\\t0.001\\t0.000\\t1024\\t99\\t4\\tstub-node\\tstub-cpu\\t0\\n' \\
      >> ${dataset_id}_splits_runtime.tsv
    cat > splits_command.log <<'EOF'
stub evaluate-splits
EOF
    """
}
