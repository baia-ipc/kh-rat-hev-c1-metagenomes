/*
 * Build bowtie2 index from HEV reference (NC_038504.1).
 *
 * Method:
 * - takes the HEV-C1 reference FASTA
 * - builds bowtie2 index for read mapping
 *
 * Usage:
 *   Import `BUILD_BOWTIE2_REFERENCE_INDEX` to create a reusable reference index
 *   for mapping depleted reads against the HEV-C1 reference.
 *
 */
process BUILD_BOWTIE2_REFERENCE_INDEX {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_reference_dir}/indexes", mode: 'copy', overwrite: true

    input:
    path(reference_fasta)

    output:
    path("hev_reference.*"), emit: indexed_reference

    script:
    """
    bowtie2-build ${reference_fasta.inspect()} hev_reference
    """
}
