/*
 * Build a reusable minimap2 index from a reference asset.
 *
 * Method:
 * - copies or decompresses the staged reference asset into a FASTA file
 * - builds one `.mmi` index with minimap2
 * - publishes the reusable index under the shared taxonomy-assembly assets
 *
 * Usage:
 *   Import `BUILD_MINIMAP2_INDEX` when a workflow needs shared minimap2
 *   indexes for contig screening against host or HEV references.
 *
 */
process BUILD_MINIMAP2_INDEX {
    tag { meta.reference_id }
    label 'taxonomy_assembly_tool'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir { "${launchDir}/${params.taxonomy_assembly_derived_dir}/minimap2_indexes/${meta.reference_id}" }, mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(reference_asset)

    output:
    tuple val(meta), path("${meta.reference_id}.mmi"), emit: indexed_reference

    script:
    def referenceName = reference_asset.name
    def referenceSource = reference_asset.toString().inspect()
    def copyCommand = referenceName.endsWith('.gz')
        ? "gzip -dc ${referenceSource} > ${meta.reference_id}.fa"
        : "cp ${referenceSource} ${meta.reference_id}.fa"
    """
    ${copyCommand}
    minimap2 -d "${meta.reference_id}.mmi" "${meta.reference_id}.fa"
    """
}
