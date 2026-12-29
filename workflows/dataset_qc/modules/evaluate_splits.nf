process EVALUATE_SPLITS {
    tag "${collection}/${dataset_name}/${train_split}_vs_${test_split}"
    conda "${projectDir}/envs/gb-qc-env.yml"

    input:
        tuple val(collection), val(dataset_name), val(train_split), val(test_split),
            val(train_path), val(test_path),
            val(seq_cols), val(label_col)
        val dataset_dir
        val similarity_threshold

    output:
        // As evaluate-classes, under split/. All sequence columns are concatenated,
        // so there is one comparison directory.
        tuple val(collection), val(dataset_name), val(train_split), val(test_split), path("split/*/*/gb-qc-report.csv"), emit: csv_results, optional: true
        tuple val(collection), val(dataset_name), val(train_split), val(test_split), path("split/*/*/gb-qc-report.html"), emit: html_results, optional: true
        tuple val(collection), val(dataset_name), val(train_split), val(test_split), path("split"), emit: results, optional: true
        // gb-qc version and command line, published beside the reports.
        tuple val(collection), val(dataset_name), val(train_split), val(test_split), path("command.log"), emit: log

    script:
    def seq_col_list = seq_cols.split(',')
    def seq_col_params = seq_col_list.collect { col -> "--sequence-column ${col}" }.join(' ')

    def train_full_path = "${dataset_dir}/${train_path}"
    def test_full_path = "${dataset_dir}/${test_path}"

    def dataset_key = "${collection}/${dataset_name}"
    def heavy_datasets = (params.heavy_split_datasets ?: [])*.toString()
    def is_heavy_dataset = heavy_datasets.contains(dataset_key)

    // Both limits follow the task's allocation. MMseqs2 otherwise sizes itself from
    // the machine (128 threads in a 32-CPU allocation on a 128-core node, throttled
    // by the cgroup). The RAM ceiling leaves headroom for the Python process.
    def split_threads = task.cpus
    def split_memory_limit = params.split_memory_limit ?: "${(task.memory.toGiga() * 0.8) as int}G"

    def command = """gb-qc evaluate-splits \\
        --train-input ${train_full_path} \\
        --test-input ${test_full_path} \\
        ${seq_col_params} \\
        --similarity-threshold ${similarity_threshold} \\
        --out-folder . \\
        --log-level DEBUG \\
        --threads ${split_threads} \\
        --split-memory-limit ${split_memory_limit}
        """

    """
    # MMseqs2 pinned to the release gb-qc is tested against, checksum-verified: a
    # different aligner would change every leakage number.
    wget -q "https://github.com/soedinglab/MMseqs2/releases/download/${params.mmseqs_version}/mmseqs-linux-avx2.tar.gz" -O mmseqs.tar.gz
    echo "${params.mmseqs_sha256}  mmseqs.tar.gz" | sha256sum -c -
    tar xzf mmseqs.tar.gz
    export PATH="\$PWD/mmseqs/bin:\$PATH"

    echo "Collection: ${collection}" > command.log
    echo "Dataset: ${dataset_name}" >> command.log
    echo "Dataset key: ${dataset_key}" >> command.log
    echo "Heavy resource profile: ${is_heavy_dataset}" >> command.log
    echo "Train split: ${train_split}" >> command.log
    echo "Test split: ${test_split}" >> command.log
    echo "Train path: ${train_full_path}" >> command.log
    echo "Test path: ${test_full_path}" >> command.log
    echo "Sequence columns: ${seq_cols}" >> command.log
    echo "Label column: ${label_col}" >> command.log
    echo "gb-qc version: \$(python -c 'import genomic_benchmarks_qc as p; print(p.__version__)')" >> command.log
    echo "MMseqs2 version: ${params.mmseqs_version}" >> command.log
    echo "Threads: ${split_threads}" >> command.log
    echo "MMseqs2 RAM limit: ${split_memory_limit}" >> command.log
    echo "" >> command.log
    echo "Running command:" >> command.log
    echo "${command}" >> command.log
    echo "" >> command.log

    eval ${command} >> command.log 2>&1

    # MMseqs2's working files (hit table, two FASTAs) would be published with
    # split/: 207.5 of the 209.7 GB a full run writes. Nothing reads them; the
    # leakage percentages are in gb-qc-report.csv.
    rm -rf split/*/*/mmseqs
    """
}
