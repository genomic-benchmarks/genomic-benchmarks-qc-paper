nextflow.enable.dsl=2

/*
 * miRBench History Pipeline - build the corpus
 *
 * Fetches and curates the two superseded public releases of
 * AGO2_eCLIP_Manakov2022 that Figure 4 / Section 2.3 compares with the audited
 * miRBench 1.0.3 release, and checks that all three are releases of one
 * dataset. The corpus stays out of the repo-root datasets/ (see bin/curate.py).
 *
 * The first of three separate launches, each with its own cost: this one
 * (minutes, login node), run_qc.sh (dataset_qc under environment overrides,
 * on SLURM) and compare.nf (draws the figure in seconds). run_qc.sh reads what
 * this step publishes by path.
 */

include { FETCH_RELEASES } from './modules/fetch_releases'
include { CURATE } from './modules/curate'
include { VERIFY_PROVENANCE } from './modules/verify_provenance'

workflow {

    main:
        log.info """\
            MIRBENCH HISTORY - CURATION
            ============================
            raw_dir     : ${params.raw_dir}
            corpus_dir  : ${params.corpus_dir}
            results_dir : ${params.results_dir}
            """
            .stripIndent()

        fetch_script_ch  = channel.value(file("${workflow.projectDir}/bin/fetch_release.py"))
        curate_script_ch = channel.value(file("${workflow.projectDir}/bin/curate.py"))
        verify_script_ch = channel.value(file("${workflow.projectDir}/bin/verify_provenance.py"))
        // Staged only so an edit invalidates -resume; curate.py imports
        // curation/utils.py by its own path.
        utils_module_ch  = channel.value(file("${workflow.projectDir}/../../curation/utils.py"))

        fetched = FETCH_RELEASES(fetch_script_ch)

        curated = CURATE(
            fetched.biased,
            fetched.v101,
            fetched.sources,
            curate_script_ch,
            utils_module_ch
        )

        // Reads the raw releases and the audited corpus, not CURATE's output, so
        // it runs in parallel. A failure stops this entry point before run_qc.sh
        // spends a SLURM allocation.
        verified = VERIFY_PROVENANCE(
            fetched.biased,
            fetched.v101,
            fetched.sources,
            verify_script_ch
        )

    publish:
        sources    = fetched.sources
        metadata   = curated.metadata
        provenance = verified.report
}

output {
    // The pins and the provenance report. The curated data is not copied here:
    // CURATE's publishDir already wrote it to corpus_dir.
    sources {
        path '.'
        mode 'copy'
    }
    metadata {
        path '.'
        mode 'copy'
    }
    provenance {
        path '.'
        mode 'copy'
    }
}
