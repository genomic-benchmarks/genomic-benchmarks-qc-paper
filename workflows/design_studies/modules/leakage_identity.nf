// The six mRNABench reporter libraries, where the construct every sequence
// carries clears the 90% threshold on its own. These measure the variable part.

process CUT_REPORTER_UTRS {
    tag "leakage_identity_reporter_libraries"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        path datasets_dir
        path cut_script

    output:
        path "reporter_utrs/*.csv", emit: utrs
        path "variable_regions.csv", emit: table

    script:
    """
    python ${cut_script} \\
        --datasets-dir ${datasets_dir} \\
        --utr-out reporter_utrs \\
        --table variable_regions.csv
    """
}

process SCAN_REPORTER_UTRS {
    tag "${dataset_name}/train_vs_${held_out}"
    conda "${projectDir}/envs/design-studies-env.yml"

    // UTRs of 25 to 100 nt against at most 223,000 training UTRs. All twelve
    // pairs together take four CPU-minutes and peak at 8.7 GB resident.
    cpus 2
    memory 16.GB
    time 1.h

    input:
        tuple val(dataset_name), val(held_out), path(held_out_csv), path(train_csv)
        val mmseqs_version
        val mmseqs_sha256

    output:
        path "leakage_identity_reporter_libraries/scans/${dataset_name}_train_vs_${held_out}.csv", emit: report
        path "leakage_identity_reporter_libraries/scans/${dataset_name}_train_vs_${held_out}.log", emit: log

    script:
    // The audit's scan in everything but its input: the same tool, aligner and
    // 90% threshold, given the UTR alone.
    def memory_limit = "${(task.memory.toGiga() * 0.8) as int}G"
    def stem = "leakage_identity_reporter_libraries/scans/${dataset_name}_train_vs_${held_out}"
    """
    wget -q "https://github.com/soedinglab/MMseqs2/releases/download/${mmseqs_version}/mmseqs-linux-avx2.tar.gz" -O mmseqs.tar.gz
    echo "${mmseqs_sha256}  mmseqs.tar.gz" | sha256sum -c -
    tar xzf mmseqs.tar.gz
    export PATH="\$PWD/mmseqs/bin:\$PATH"

    mkdir -p leakage_identity_reporter_libraries/scans
    {
        echo "gb-qc version: \$(python -c 'import genomic_benchmarks_qc as p; print(p.__version__)')"
        echo "MMseqs2 version: ${mmseqs_version}"
        echo ""
    } > ${stem}.log
    gb-qc evaluate-splits \\
        --train-input ${train_csv} \\
        --test-input ${held_out_csv} \\
        --sequence-column sequence \\
        --similarity-threshold 90 \\
        --out-folder scan \\
        --threads ${task.cpus} \\
        --split-memory-limit ${memory_limit} >> ${stem}.log 2>&1
    cp scan/split/sequence/*/gb-qc-report.csv ${stem}.csv
    """
}

process SUMMARISE_REPORTER_SCANS {
    tag "leakage_identity_reporter_libraries"
    conda "${projectDir}/envs/design-studies-env.yml"

    input:
        path variable_regions
        path reports
        path qc_results_dir
        path summarise_script

    output:
        path "leakage_identity_reporter_libraries/utr_leakage.csv", emit: table

    script:
    """
    python ${summarise_script} \\
        --variable-regions ${variable_regions} \\
        --reports ${reports} \\
        --qc-results-dir ${qc_results_dir} \\
        --out leakage_identity_reporter_libraries
    """
}
