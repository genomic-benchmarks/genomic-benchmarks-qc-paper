nextflow.enable.dsl=2

include { GENERATE_SYNTHETIC_DATASETS } from './modules/generate_synthetic_datasets'
include { FETCH_MMSEQS } from './modules/fetch_mmseqs'
include { EVALUATE_CLASSES_RUNTIME } from './modules/evaluate_classes_runtime'
include { EVALUATE_SPLITS_RUNTIME } from './modules/evaluate_splits_runtime'
include { GENERATE_RUNTIME_PLOTS } from './modules/generate_runtime_plots'

def asList(value) {
    if (value == null) {
        return []
    }
    if (value instanceof Collection) {
        return value
    }
    def text = value.toString().trim()
    if (!text) {
        return []
    }
    return text.split(/[\s,]+/).findAll { entry -> entry }
}

workflow {
    main:
        def sequence_lengths = asList(params.sequence_lengths).collect { value -> value as int }
        def sequence_counts = asList(params.sequence_counts).collect { value -> value as int }
        // `as int`: a CLI parameter is a String, and `1..'1'` runs to 49 (the code
        // point of '1'), so `--replicates 1` would silently give 49 replicates.
        def replicates = params.replicates as int
        def sequence_lengths_text = sequence_lengths.join(', ')
        def sequence_counts_text = sequence_counts.join(', ')

        log.info """\
            QC RUNTIME BENCHMARK
            =====================
            results_dir      : ${params.results_dir}
            sequence_lengths : ${sequence_lengths_text}
            sequence_counts  : ${sequence_counts_text}
            replicates       : ${replicates}
            train_fraction   : ${params.train_fraction}
            class_balance    : ${params.class_balance}
            similarity       : ${params.similarity_threshold}
            max_forks        : ${params.max_forks}
            """.stripIndent()

        def benchmark_items = []
        def combo_index = 0
        sequence_lengths.each { sequence_length ->
            sequence_counts.each { sequence_count ->
                (1..replicates).each { replicate ->
                    combo_index += 1
                    def dataset_id = "len${sequence_length}_n${sequence_count}_r${replicate}"
                    def seed = params.seed + combo_index
                    benchmark_items << [
                        dataset_id,
                        sequence_length,
                        sequence_count,
                        replicate,
                        params.train_fraction,
                        params.class_balance,
                        seed
                    ]
                }
            }
        }

        benchmark_ch = channel.fromList(benchmark_items)

        generated = GENERATE_SYNTHETIC_DATASETS(benchmark_ch)
        generated_bundle_ch = generated.dataset_bundle

        // A value channel (no queue input), so one download feeds every split task.
        mmseqs_ch = FETCH_MMSEQS().bin

        classes_runtime = EVALUATE_CLASSES_RUNTIME(
            generated_bundle_ch,
            params.sequence_column,
            params.label_column
        )

        splits_runtime = EVALUATE_SPLITS_RUNTIME(
            generated_bundle_ch,
            mmseqs_ch,
            params.sequence_column,
            params.similarity_threshold,
            params.split_memory_limit
        )

        runtime_files = classes_runtime.runtime
            .mix(splits_runtime.runtime)
            .collect()
            .map { files -> files.sort { left, right -> left.toString() <=> right.toString() } }

        // Staged as inputs, so editing the plotting code, the style module or the
        // figure registry (both symlinks into common/bin/) re-runs this task.
        GENERATE_RUNTIME_PLOTS(
            runtime_files,
            channel.value(file("${workflow.projectDir}/bin/plot_runtime_results.py")),
            channel.value(file("${workflow.projectDir}/bin/audit_style.py")),
            channel.value(file("${workflow.projectDir}/bin/manuscript_items.py")),
        )
}

