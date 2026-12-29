nextflow.enable.dsl=2

/*
 * Dataset QC pipeline: runs genomic-benchmarks-qc over the curated collections and
 * publishes the per-comparison reports plus combined tables. Interpreting them is
 * dataset_audit's job, which reads the tables and never re-runs the QC.
 */

include { PARSE_METADATA } from './modules/parse_metadata'
include { VALIDATE_METADATA } from './modules/validate_metadata'
include { EVALUATE_CLASSES } from './modules/evaluate_classes'
include { EVALUATE_SPLITS } from './modules/evaluate_splits'
include { COMBINE_CLASSES_RESULTS } from './modules/combine_classes_results'
include { COMBINE_SPLITS_RESULTS } from './modules/combine_splits_results'
include { PREPARE_ZENODO_ARCHIVE } from './modules/prepare_zenodo_archive'
include { DERIVE_DATA4AGENTS_RECORD } from './modules/derive_data4agents_record'

// A list from nextflow.config, a comma-separated String from `--collections A,B`.
def resolve_collections(value) {
    if (value instanceof CharSequence) {
        return value.toString().split(',').collect { entry -> entry.trim() }.findAll { entry -> entry }
    }
    return value as List
}

// A glob output is a list for several matches but a bare path for one, and
// iterating a bare path walks its name components.
def as_file_list(report_files) {
    return report_files instanceof List ? report_files : [report_files]
}

// With several sequence columns gb-qc also writes a `merged` report over all of
// them; the combined tables carry that one, one row set per dataset/split.
def select_report(report_files) {
    def files = as_file_list(report_files)
    def merged = files.find { report -> report.parent.parent.name == 'merged' }
    return merged ?: files[0]
}

/*
 * The report globs are `optional: true` (a task with nothing to compare writes no
 * report), so a glob that stops matching, e.g. after a gb-qc release renames its
 * report, emits nothing and the run dies at publish with "Cannot access first()
 * element from an empty List". This names the cause instead.
 */
def require_reports(records, subcommand, module_file) {
    if (records.isEmpty()) {
        error(
            "No ${subcommand} report files were collected: the report glob in " +
            "${module_file} matched nothing in any task.\n" +
            "The gb-qc runs themselves may well have succeeded - look inside a task's " +
            "work directory to see what file names it actually wrote, and check them " +
            "against the glob. A renamed report in a new gb-qc version looks exactly " +
            "like this."
        )
    }
    return records
}

workflow {

    main:
        def collections = resolve_collections(params.collections)

        log.info """\
            DATASET QC PIPELINE
            ===================
            dataset_dir          : ${params.dataset_dir}
            results_dir          : ${params.results_dir}
            end_position         : ${params.end_position ?: 'tool default (to the last position 50 sequences of each class reach)'}
            min_coverage         : ${params.min_coverage ?: 'tool default (0.25)'}
            max_labels           : ${params.max_labels}
            similarity_threshold : ${params.similarity_threshold}
            metadata_schema      : ${params.metadata_schema}
            collections          : ${collections.join(', ')}
            """
            .stripIndent()

        collection_ch = channel.fromList(collections)

        parse_script_ch = channel.value(file("${workflow.projectDir}/bin/parse_metadata.py"))
        validate_script_ch = channel.value(file("${workflow.projectDir}/bin/validate_metadata.py"))
        combine_script_ch = channel.value(file("${workflow.projectDir}/bin/combine_classes_results.py"))
        combine_splits_script_ch = channel.value(file("${workflow.projectDir}/bin/combine_splits_results.py"))
        combine_common_ch = channel.value(file("${workflow.projectDir}/bin/combine_common.py"))

        schema_file_ch = channel.value(file(params.metadata_schema))

        validated_metadata = VALIDATE_METADATA(
            collection_ch,
            params.dataset_dir,
            schema_file_ch,
            validate_script_ch
        )

        // VALIDATE_METADATA writes a .flag only on PASS. Only passed collections go on;
        // with none, abort here rather than with the cryptic publish-time
        // "Cannot access first() element from an empty List".
        valid_collections_ch = validated_metadata.validation_flag
            .map { flag_path ->
                // "BEACON_metadata_validation.flag" -> "BEACON"
                flag_path.getName().replace("_metadata_validation.flag", "")
            }
            .toList()
            .map { passed ->
                def requested     = collections as List
                def passed_sorted = (passed as List).sort()
                def failed_sorted = (requested - passed).sort()

                log.info "Metadata validation: ${passed_sorted.size()} of ${requested.size()} collection(s) passed."
                if (passed_sorted) {
                    log.info "  Passed: ${passed_sorted.join(', ')}"
                }
                if (failed_sorted) {
                    log.warn "  Failed (skipped, see validation reports): ${failed_sorted.join(', ')}"
                }

                if (passed_sorted.isEmpty()) {
                    error(
                        "Metadata validation failed for ALL ${requested.size()} requested collection(s): " +
                        "${requested.sort().join(', ')}.\n" +
                        "There is nothing left to process. Inspect the *_metadata_validation.txt reports " +
                        "(published under '${params.results_dir}/validation') to see why each collection failed."
                    )
                }

                return passed_sorted
            }
            .flatten()

        parsed_metadata = PARSE_METADATA(
            valid_collections_ch,
            params.dataset_dir,
            params.max_labels,
            parse_script_ch
        )

        // One tuple per dataset/split.
        dataset_split_ch = parsed_metadata.dataset_info
            .splitCsv(header: true, sep: '\t')
            .map { row ->
                tuple(
                    row.collection,
                    row.dataset_name,
                    row.split,
                    row.dataset_path,
                    row.seq_cols,
                    row.label_col,
                    row.regression,
                    row.num_labels
                )
            }

        // Per dataset, train against each other split.
        split_pair_ch = dataset_split_ch
            .map { split_record ->
                def collection_name = split_record[0]
                def dataset_name = split_record[1]
                def split_name = split_record[2]
                def dataset_path = split_record[3]
                def seq_cols = split_record[4]
                def label_col = split_record[5]

                tuple(
                    [collection_name, dataset_name],
                    [
                        collection_name: collection_name,
                        dataset_name: dataset_name,
                        dataset_path: dataset_path,
                        split_name: split_name,
                        seq_cols: seq_cols,
                        label_col: label_col
                    ]
                )
            }
            .groupTuple()
            .flatMap { grouped_record ->
                def dataset_key = grouped_record[0]
                def dataset_records = grouped_record[1]
                def split_pairs = []

                def train_records = dataset_records.findAll { split_record -> split_record.split_name == 'train' }
                def non_train_records = dataset_records.findAll { split_record -> split_record.split_name != 'train' }

                train_records.each { train_split ->
                    non_train_records.each { other_split ->
                        split_pairs << tuple(
                            dataset_key[0],
                            dataset_key[1],
                            train_split.split_name,
                            other_split.split_name,
                            train_split.dataset_path,
                            other_split.dataset_path,
                            train_split.seq_cols,
                            train_split.label_col
                        )
                    }
                }

                return split_pairs
            }

        // Nextflow refuses a null process input, so "let gb-qc decide" travels as
        // 'auto' and the process drops the flag. As inputs, not params read inside the
        // process, they are part of the task hash: changing the window re-runs the checks.
        evaluated_classes = EVALUATE_CLASSES(
            dataset_split_ch,
            params.dataset_dir,
            params.end_position ?: 'auto',
            params.min_coverage ?: 'auto'
        )

        evaluated_splits = EVALUATE_SPLITS(
            split_pair_ch,
            params.dataset_dir,
            params.similarity_threshold
        )

        // One manifest line per report, for the combine steps.
        result_metadata = evaluated_classes.csv_results
            .map { collection, dataset_name, split, csv_files ->
                "${select_report(csv_files)}\t${collection}\t${dataset_name}\t${split}"
            }
            .toList()
            .map { records -> require_reports(records, 'evaluate-classes', 'modules/evaluate_classes.nf') }

        split_result_metadata = evaluated_splits.csv_results
            .map { collection, dataset_name, train_split, test_split, csv_files ->
                "${select_report(csv_files)}\t${collection}\t${dataset_name}\t${train_split}\t${test_split}"
            }
            .toList()
            .map { records -> require_reports(records, 'evaluate-splits', 'modules/evaluate_splits.nf') }

        combined_results = COMBINE_CLASSES_RESULTS(
            result_metadata,
            combine_script_ch,
            combine_common_ch
        )

        combined_split_results = COMBINE_SPLITS_RESULTS(
            split_result_metadata,
            combine_splits_script_ch,
            combine_common_ch
        )

        // Publishable archives: one zip of HTML reports per dataset, named
        // class/<split>/<seq_col>.html and split/<train>_<test>.html (see
        // modules/prepare_zenodo_archive.nf).
        //
        // gb-qc lower-cases its directory names (noncodingRNA -> noncodingrna), so
        // reports are joined back to their metadata row, 1:1 on (collection, dataset,
        // split), to restore the column name as the dataset spells it.
        class_seq_cols_ch = dataset_split_ch
            .map { collection, dataset_name, split, _dataset_path, seq_cols, _label_col, _regression, _num_labels ->
                tuple(collection, dataset_name, split, seq_cols)
            }

        class_archive_entries = evaluated_classes.html_results
            .join(class_seq_cols_ch, by: [0, 1, 2])
            .flatMap { collection, dataset_name, split, html_files, seq_cols ->
                // Lower-cased name -> metadata spelling; gb-qc's `merged` maps to itself.
                def column_names = seq_cols.split(',')
                    .collectEntries { column -> [(column.toLowerCase()): column] }

                as_file_list(html_files).collect { report ->
                    def report_dir = report.parent.parent.name
                    def column_name = column_names.getOrDefault(report_dir, report_dir)

                    tuple(
                        "${collection}-${dataset_name}",
                        "class/${split}/${column_name}.html",
                        report
                    )
                }
            }

        // evaluate-splits concatenates all sequence columns, so one report per
        // comparison. Should that change, the suffix keeps two reports from
        // silently overwriting each other in the archive.
        split_archive_entries = evaluated_splits.html_results
            .flatMap { collection, dataset_name, train_split, test_split, html_files ->
                def files = as_file_list(html_files)

                files.collect { report ->
                    def column_suffix = files.size() > 1 ? "_${report.parent.parent.name}" : ""

                    tuple(
                        "${collection}-${dataset_name}",
                        "split/${train_split}_${test_split}${column_suffix}.html",
                        report
                    )
                }
            }

        // groupTuple without `size:` waits for both channels to close, so each archive
        // is written once, after all its reports exist. ifEmpty guards the optional
        // html globs as require_reports guards the csv ones; otherwise a broken glob
        // publishes an empty zenodo/ silently.
        archive_entries = class_archive_entries
            .mix(split_archive_entries)
            .groupTuple()
            .ifEmpty {
                error(
                    "No HTML reports were collected, so there is nothing to archive: the " +
                    "html_results globs in modules/evaluate_classes.nf and " +
                    "modules/evaluate_splits.nf matched nothing in any task.\n" +
                    "Look inside a task's work directory to see what file names gb-qc " +
                    "actually wrote and check them against the globs - a renamed report " +
                    "in a new gb-qc version looks exactly like this."
                )
            }

        zenodo_archives_out = PREPARE_ZENODO_ARCHIVE(archive_entries)

        // The second Zenodo record: the same tables and archives without the test
        // splits (bin/derive_data4agents_record.py).
        data4agents = DERIVE_DATA4AGENTS_RECORD(
            combined_split_results.combined,
            combined_results.combined,
            combined_results.combined_full,
            zenodo_archives_out.archive.collect(),
            channel.value(file("${workflow.projectDir}/bin/derive_data4agents_record.py"))
        )

    publish:
        metadata_validation_reports = validated_metadata.validation_reports
        validation_flag = validated_metadata.validation_flag
        metadata_dset_info = parsed_metadata.dataset_info
        class_results = evaluated_classes.results
        class_logs = evaluated_classes.log
        split_results = evaluated_splits.results
        split_logs = evaluated_splits.log
        combined_results_csv = combined_results.combined
        combined_results_full_csv = combined_results.combined_full
        combined_splits_results_csv = combined_split_results.combined
        zenodo_archives = zenodo_archives_out.archive
        data4agents_record = data4agents.record

}

output {
    metadata_validation_reports {
        path "validation"
        mode 'copy'
    }
    validation_flag {
        path "validation"
        mode 'copy'
    }
    metadata_dset_info {
        path "metadata"
        mode 'copy'
    }
    class_results {
        path { collection, dataset_name, split, _results -> "datasets/${collection}/${dataset_name}/${split}" }
        mode 'copy'
    }
    split_results {
        path { collection, dataset_name, train_split, test_split, _results -> "datasets/${collection}/${dataset_name}/splits/${train_split}_vs_${test_split}" }
        mode 'copy'
    }
    // command.log (gb-qc version, command line) goes beside its tree, not left in work/.
    class_logs {
        path { collection, dataset_name, split, _log -> "datasets/${collection}/${dataset_name}/${split}" }
        mode 'copy'
    }
    split_logs {
        path { collection, dataset_name, train_split, test_split, _log -> "datasets/${collection}/${dataset_name}/splits/${train_split}_vs_${test_split}" }
        mode 'copy'
    }
    combined_results_csv {
        path "."
        mode 'copy'
    }
    combined_results_full_csv {
        path "."
        mode 'copy'
    }
    combined_splits_results_csv {
        path "."
        mode 'copy'
    }
    // Flat: a Zenodo deposition is a flat list of files.
    zenodo_archives {
        path "zenodo"
        mode 'copy'
    }
    data4agents_record {
        path "."
        mode 'copy'
    }
}
