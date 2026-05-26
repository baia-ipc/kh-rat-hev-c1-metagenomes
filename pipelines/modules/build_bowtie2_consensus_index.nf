/*
 * Build bowtie2 indexes from sample consensus FASTA files.
 *
 * Method:
 * - takes consensus FASTA from each sample
 * - builds bowtie2 index for read mapping
 *
 * Usage:
 *   Import `BUILD_BOWTIE2_CONSENSUS_INDEX` when consensus sequences are
 *   available and read mapping with bowtie2 is needed.
 *
 */
process BUILD_BOWTIE2_CONSENSUS_INDEX {
    tag { sample_id }
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_consensus_dir}/indexes", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)

    output:
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.consensus.*"), emit: indexed_consensus

    script:
    """
    bowtie2-build ${consensus_fasta.inspect()} ${sample_id}.${assembler}.consensus
    """
}
