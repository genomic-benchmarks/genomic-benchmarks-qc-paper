process EVALUATE_CLASSES_RUNTIME {
    tag "$dataset_id"
    label 'evaluate_classes'
    conda "${projectDir}/envs/qc_runtime_env.yml"

    publishDir { "${params.results_dir}/classes/${dataset_id}" }, mode: 'copy', overwrite: true

    input:
        tuple val(dataset_id), val(sequence_length), val(sequence_count), val(replicate),
            val(train_fraction), val(class_balance), val(seed),
            path(dataset_csv), path(train_csv), path(test_csv), path(manifest_json)
        val sequence_column
        val label_column

    output:
        path 'classes_results', emit: results
        path "${dataset_id}_classes_runtime.tsv", emit: runtime
        path 'classes_command.log', emit: log

    script:
    // Time out 10 min before Slurm would kill the task, so an over-long grid point
    // still writes its row, as a timeout.
    def timeout_seconds = Math.max(60L, (task.time.toSeconds() as long) - 600L)
    """
    mkdir -p classes_results

    # Warm the interpreter and imports before timing: cold, `gb-qc --help` costs
    # ~28 s (up to ~165 s when many tasks start at once), warm ~1.5 s.
    gb-qc --help > /dev/null 2>&1 || true

    # Startup (boot plus import, warm, on this node), subtracted for runtime_net_seconds.
    /usr/bin/time -f "%e" -o startup_seconds.txt gb-qc --help > /dev/null 2>&1 || true
    startup_seconds=\$(tail -n 1 startup_seconds.txt)

    set +e
    /usr/bin/time -f "%e\\t%U\\t%S\\t%M\\t%P" -o classes_time.txt \\
      timeout -k 60 ${timeout_seconds} \\
      gb-qc evaluate-classes \\
        --input ${dataset_csv} \\
        --sequence-column ${sequence_column} \\
        --label-column ${label_column} \\
        --out-folder classes_results \\
        --end-position ${sequence_length} \\
        --log-level DEBUG \\
        > classes_command.log 2>&1
    status=\$?
    set -e

    # On failure /usr/bin/time prepends a "Command exited with non-zero status" line,
    # so read the last line.
    IFS=\$'\\t' read -r runtime_seconds user_seconds sys_seconds max_rss_kb cpu_percent \\
      <<< "\$(tail -n 1 classes_time.txt)"
    cpu_percent=\${cpu_percent%\\%}

    runtime_net_seconds=\$(awk -v total="\$runtime_seconds" -v startup="\$startup_seconds" \\
      'BEGIN { net = total - startup; if (net < 0) net = 0; printf "%.2f", net }')

    cpu_model=\$(awk -F': ' '/^model name/ { print \$2; exit }' /proc/cpuinfo | tr -d '\\t')
    : "\${cpu_model:=unknown}"

    printf 'tool\\tdataset_id\\tsequence_length\\tsequence_count\\treplicate\\truntime_seconds\\tstartup_seconds\\truntime_net_seconds\\tuser_seconds\\tsys_seconds\\tmax_rss_kb\\tcpu_percent\\tthreads\\thostname\\tcpu_model\\tstatus\\n' \\
      > ${dataset_id}_classes_runtime.tsv
    printf 'evaluate-classes\\t${dataset_id}\\t${sequence_length}\\t${sequence_count}\\t${replicate}\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t${task.cpus}\\t%s\\t%s\\t%s\\n' \\
      "\$runtime_seconds" "\$startup_seconds" "\$runtime_net_seconds" \\
      "\$user_seconds" "\$sys_seconds" "\$max_rss_kb" "\$cpu_percent" \\
      "\$HOSTNAME" "\$cpu_model" "\$status" \\
      >> ${dataset_id}_classes_runtime.tsv

    # Exit 0 on a failed grid point: the row carries the status, and the plotting
    # step separates failures.
    if [ "\$status" -ne 0 ]; then
        echo "WARNING: evaluate-classes on ${dataset_id} exited \$status (recorded, not fatal)" >&2
    fi
    exit 0
    """

    stub:
    """
    report_dir=classes_results/class/${sequence_column}/0_vs_1
    mkdir -p "\$report_dir/plots"
    cat > "\$report_dir/gb-qc-report.csv" <<'EOF'
Check,Flag,AU-ROC,AU-PR,Accuracy
Sequence lengths,Pass,0.50,0.50,0.50
EOF
    cat > "\$report_dir/gb-qc-report.html" <<'EOF'
<html><body>stub</body></html>
EOF
    touch "\$report_dir/plots/per_position_nucleotide_content.png"
    printf 'tool\\tdataset_id\\tsequence_length\\tsequence_count\\treplicate\\truntime_seconds\\tstartup_seconds\\truntime_net_seconds\\tuser_seconds\\tsys_seconds\\tmax_rss_kb\\tcpu_percent\\tthreads\\thostname\\tcpu_model\\tstatus\\n' \\
      > ${dataset_id}_classes_runtime.tsv
    printf 'evaluate-classes\\tstub\\t4\\t2\\t1\\t0.001\\t0.000\\t0.001\\t0.001\\t0.000\\t1024\\t99\\t1\\tstub-node\\tstub-cpu\\t0\\n' \\
      >> ${dataset_id}_classes_runtime.tsv
    cat > classes_command.log <<'EOF'
stub evaluate-classes
EOF
    """
}
