/*
 * Download a tree reference sequence directly to flat directory (no subdirectories).
 *
 * Method:
 * - downloads an accession-resolved FASTA from NCBI nucleotide EUtils
 * - stores the file directly in tree_reference directory with accession as filename
 * - emits a JSON metadata record describing the downloaded asset
 *
 * Usage:
 *   Import `DOWNLOAD_TREE_REFERENCE_ACCESSION` into a workflow that provides one
 *   metadata map per tree reference accession.
 *
 */
process DOWNLOAD_TREE_REFERENCE_ACCESSION {
    tag { "${meta.accession}" }
    label 'tree_refdata_download'
    conda "${projectDir}/../${params.input_qc_env}"
    publishDir "${launchDir}/${params.tree_refdata_prep_download_metadata_dir}", mode: 'copy', overwrite: true

    input:
    val(meta)

    output:
    tuple val(meta), path("${meta.accession}.download.json")

    script:
    def forceFlag = params.force_refdata_download ? '--force' : ''
    """
    python3 ${projectDir}/../scripts/refdata_preparation/download_tree_reference_flat.py \\
      ${meta.accession.inspect()} \\
      ${"${launchDir}/${params.tree_refdata_dir}".inspect()} \\
      ${params.tree_refdata_dir.inspect()} \\
      --reference-id ${meta.reference_id.inspect()} \\
      --meta-json ${"${meta.accession}.download.json".inspect()} \\
      ${forceFlag}
    """
}
