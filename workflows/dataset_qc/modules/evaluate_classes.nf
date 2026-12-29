process EVALUATE_CLASSES {
    tag "${collection}/${dataset_name}/${split}"
    conda "${projectDir}/envs/gb-qc-env.yml"

    input:
        tuple val(collection), val(dataset_name), val(split), val(dataset_path),
            val(seq_cols), val(label_col), val(regression), val(num_labels)
        val dataset_dir
        val end_position
        val min_coverage

    output:
        // gb-qc writes class/<seq_col>/<comparison>/gb-qc-report.{csv,html}. The
        // globs pick out the reports; `results` is the whole tree, for publishing.
        tuple val(collection), val(dataset_name), val(split), path("class/*/*/gb-qc-report.csv"), emit: csv_results, optional: true
        tuple val(collection), val(dataset_name), val(split), path("class/*/*/gb-qc-report.html"), emit: html_results, optional: true
        tuple val(collection), val(dataset_name), val(split), path("class"), emit: results, optional: true
        // gb-qc version and command line, published beside the reports.
        tuple val(collection), val(dataset_name), val(split), path("command.log"), emit: log

    script:
    def seq_col_list = seq_cols.split(',')
    def seq_col_params = seq_col_list.collect { col -> "--sequence-column ${col}" }.join(' ')

    def regression_param = regression == "true" ? "--regression" : ""

    // gb-qc prints --input in every report header, and the reports go to Zenodo, so
    // the input is read through a datasets/ link: no machine path in the header.
    def dset_path = "datasets/${dataset_path.toString().replaceFirst(/^\.\//, '')}"

    // 'auto' (a null param) drops the flag entirely: omitting --end-position is not
    // the same as passing a large number. Likewise --min-coverage.
    def end_position_param = end_position.toString() == 'auto' ? "" : "--end-position ${end_position}"
    def min_coverage_param = min_coverage.toString() == 'auto' ? "" : "--min-coverage ${min_coverage}"

    def command = """gb-qc evaluate-classes \\
        --input ${dset_path} \\
        ${seq_col_params} \\
        --label-column ${label_col} \\
        ${regression_param} \\
        --out-folder . \\
        ${end_position_param} \\
        ${min_coverage_param} \\
        --log-level DEBUG
        """

    """
    echo "Collection: ${collection}" > command.log
    echo "Dataset: ${dataset_name}" >> command.log
    echo "Split: ${split}" >> command.log
    echo "Dataset path: ${dataset_dir}/${dataset_path}" >> command.log
    echo "Sequence columns: ${seq_cols}" >> command.log
    echo "Label column: ${label_col}" >> command.log
    echo "Regression: ${regression}" >> command.log
    echo "Num labels: ${num_labels}" >> command.log
    echo "gb-qc version: \$(python -c 'import genomic_benchmarks_qc as p; print(p.__version__)')" >> command.log
    echo "" >> command.log
    echo "Running command:" >> command.log
    echo "${command}" >> command.log
    echo "" >> command.log

    ln -s ${dataset_dir} datasets
    eval ${command} >> command.log 2>&1
    """
}
