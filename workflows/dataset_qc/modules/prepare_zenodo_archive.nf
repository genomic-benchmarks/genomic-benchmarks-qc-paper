/*
 * One archive per dataset: its HTML reports, renamed (not recomputed) so the path
 * says what each is about:
 *
 *     <collection>-<dataset>/
 *       split/<train>_<test>.html
 *       class/<split>/<seq_col>.html
 *
 * gb-qc inlines every plot as base64, so the plots/ PNGs are left out.
 */
process PREPARE_ZENODO_ARCHIVE {
    tag "${archive_name}"
    conda "${projectDir}/envs/archive-env.yml"

    input:
        // Every report is gb-qc-report.html, which a plain `path` refuses to stage
        // ("input file name collision"), hence the indexed stageAs. `targets` carries
        // each one's archive name.
        tuple val(archive_name), val(targets), path(reports, stageAs: 'report_*.html')

    output:
        path "${archive_name}.zip", emit: archive

    script:
    // One file stages as `report_.html`, several as `report_1.html`, ..., so use
    // the staged names, never the pattern. Staging keeps channel order, which pairs
    // each report with its target.
    def report_list = reports instanceof List ? reports : [reports]
    def copy_lines = [report_list, targets]
        .transpose()
        .collect { report, target -> "install -D -m 644 '${report}' '${archive_name}/${target}'" }
        .join('\n    ')

    """
    ${copy_lines}

    # -X drops uid/gid and extended timestamps, which would otherwise make the same
    # reports zip to different bytes on another machine or account.
    zip -r -q -X '${archive_name}.zip' '${archive_name}'

    # What went in, checkable without unzipping.
    unzip -l '${archive_name}.zip'
    """
}
