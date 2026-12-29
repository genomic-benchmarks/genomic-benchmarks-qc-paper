process FETCH_MMSEQS {
    tag "${params.mmseqs_version}"
    label 'generate'

    // Kept across runs, keyed by release, so no download sits inside a benchmark run.
    // A stub run stores under its own key: its fake `mmseqs` would otherwise be reused
    // by the next real run, failing every split task.
    storeDir { "${projectDir}/../../.mmseqs_cache/${params.mmseqs_version}${workflow.stubRun ? '_stub' : ''}" }

    output:
        path 'mmseqs', emit: bin

    script:
    """
    # Pinned release, checksum-verified, as in dataset_qc.
    wget -q "https://github.com/soedinglab/MMseqs2/releases/download/${params.mmseqs_version}/mmseqs-linux-avx2.tar.gz" -O mmseqs.tar.gz
    echo "${params.mmseqs_sha256}  mmseqs.tar.gz" | sha256sum -c -
    tar xzf mmseqs.tar.gz
    rm -f mmseqs.tar.gz
    test -x mmseqs/bin/mmseqs
    """

    stub:
    """
    mkdir -p mmseqs/bin
    printf '#!/bin/bash\\necho stub mmseqs\\n' > mmseqs/bin/mmseqs
    chmod +x mmseqs/bin/mmseqs
    """
}
