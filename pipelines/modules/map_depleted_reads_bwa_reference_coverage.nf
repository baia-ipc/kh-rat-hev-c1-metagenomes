/*
 * Map host-depleted reads to the HEV-C1 reference with bwa mem and compute per-position depth.
 *
 * Method:
 * - indexes the HEV-C1 reference and maps host-depleted reads with bwa mem (local
 *   alignment tolerates divergence from the reference)
 * - sorts/indexes the BAM and emits per-position depth (samtools depth -a) in
 *   reference coordinates
 *
 * Usage:
 *   Import `MAP_DEPLETED_READS_BWA_REFERENCE_COVERAGE` to produce host-depleted
 *   read coverage depth for the coverage summary table.
 *
 */
process MAP_DEPLETED_READS_BWA_REFERENCE_COVERAGE {
    tag { sample_id }
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_bwa_reference_dir}/bam", mode: 'copy', overwrite: true, pattern: "*.bam*"

    input:
    tuple val(sample_id), path(read1), path(read2), path(reference_fasta)

    output:
    tuple val(sample_id), path("${sample_id}.reference.depleted.depth.tsv"), emit: depth_tsv
    tuple val(sample_id), path("${sample_id}.reference.depleted.sorted.bam"), path("${sample_id}.reference.depleted.sorted.bam.bai"), emit: mapped_bam

    script:
    """
    cp ${reference_fasta.inspect()} reference.fa
    bwa index reference.fa
    bwa mem -t ${task.cpus} reference.fa ${read1.inspect()} ${read2.inspect()} | \\
      samtools sort -o ${sample_id}.reference.depleted.sorted.bam
    samtools index ${sample_id}.reference.depleted.sorted.bam
    samtools depth -a ${sample_id}.reference.depleted.sorted.bam > ${sample_id}.reference.depleted.depth.tsv
    """
}
