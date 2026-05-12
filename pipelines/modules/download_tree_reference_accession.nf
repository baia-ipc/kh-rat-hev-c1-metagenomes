/*
 * Download a tree reference sequence by accession from NCBI.
 *
 * Method:
 * - downloads an accession-resolved FASTA from NCBI nucleotide EUtils
 * - stores the file in the tree refdata directory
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
    tuple val(meta), path("${meta.reference_id}__${meta.accession}.download.json")

    script:
    def forceFlag = params.force_refdata_download ? '--force' : ''
    """
    python3 ${projectDir}/../scripts/refdata_preparation/download_nucleotide_reference.py \\
      ${meta.reference_id.inspect()} \\
      ${meta.organism.inspect()} \\
      ${meta.accession.inspect()} \\
      ${meta.accession_kind.inspect()} \\
      ${meta.intended_use.inspect()} \\
      ${"${launchDir}/${params.tree_refdata_dir}".inspect()} \\
      ${params.tree_refdata_dir.inspect()} \\
      --meta-json ${"${meta.reference_id}__${meta.accession}.download.json".inspect()} \\
      ${forceFlag}
    """
}
