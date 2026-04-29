/*
 * Download an assembly file, given the accession listed in the reference manifest.
 *
 * Method:
 * - resolves the accession through NCBI assembly EUtils
 * - downloads the authoritative genomic FASTA archive
 * - stores the unchanged file in the configured refdata directory
 * - emits a JSON metadata record describing the downloaded asset
 *
 * Usage:
 *   Import `DOWNLOAD_GENOME_ASSEMBLY` into a workflow that provides one
 *   metadata map per reference accession.
 *
 */
process DOWNLOAD_GENOME_ASSEMBLY {
    tag { "${meta.reference_id}:${meta.accession}" }
    label 'refdata_download'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.refdata_prep_download_metadata_dir}", mode: 'copy', overwrite: true

    input:
    val(meta)

    output:
    tuple val(meta), path("${meta.reference_id}__${meta.accession}.download.json")

    script:
    def forceFlag = params.force_refdata_download ? '--force' : ''
    """
    python3 ${projectDir}/../scripts/refdata_preparation/download_genome_assembly.py \\
      ${meta.reference_id.inspect()} \\
      ${meta.organism.inspect()} \\
      ${meta.accession.inspect()} \\
      ${meta.accession_kind.inspect()} \\
      ${meta.intended_use.inspect()} \\
      ${"${launchDir}/${params.refdata_dir}".inspect()} \\
      ${params.refdata_dir.inspect()} \\
      --meta-json ${"${meta.reference_id}__${meta.accession}.download.json".inspect()} \\
      ${forceFlag}
    """
}
