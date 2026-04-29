/*
 * Build a BWA index from a host reference asset.
 *
 * Method:
 * - copies or decompresses the reference asset into a derived FASTA
 * - builds the BWA index files for that FASTA
 * - emits the staged FASTA plus all index sidecars
 *
 * Usage:
 *   Import `BUILD_BWA_INDEX` when host-depletion workflows need a reusable BWA
 *   index derived from a reference asset in `refdata/`.
 *
 */
process BUILD_BWA_INDEX {
    tag { meta.reference_id }
    label 'host_depletion_index'
    conda "/home/baia/prj/hev-c1/code-test/${params.host_depletion_env}"
    publishDir { "${launchDir}/${params.host_depletion_index_dir}/${meta.reference_id}" }, mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(reference_asset)

    output:
    tuple val(meta), path("${meta.reference_id}.fa*"), emit: indexed_reference

    script:
    def referenceName = reference_asset.name
    def referenceSource = reference_asset.toString().inspect()
    def copyCommand = referenceName.endsWith('.gz')
        ? "gzip -dc ${referenceSource} > ${meta.reference_id}.fa"
        : "cp ${referenceSource} ${meta.reference_id}.fa"
    """
    ${copyCommand}
    bwa index "${meta.reference_id}.fa"
    """
}
