/*
 * Map host-depleted reads to consensus or reference using bwa mem.
 *
 * Method:
 * - maps paired-end reads to indexed reference with bwa mem (local alignment tolerates divergence)
 * - sorts and indexes the resulting BAM file
 *
 * Usage:
 *   Import `MAP_DEPLETED_READS_BWA_CONSENSUS` for consensus mapping
 *   Import `MAP_DEPLETED_READS_BWA_REFERENCE` for reference mapping
 *
 */

process MAP_DEPLETED_READS_BWA_CONSENSUS {
    tag { sample_id }
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_consensus_dir}/bam", mode: 'copy', overwrite: true, pattern: "*.bam*"

    input:
    tuple val(sample_id), val(assembler), path(read1), path(read2), path(consensus_fasta)

    output:
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.consensus.sorted.bam"), path("${sample_id}.${assembler}.consensus.sorted.bam.bai"), emit: mapped_bam

    script:
    """
    cp ${consensus_fasta.inspect()} consensus.fa
    bwa index consensus.fa
    bwa mem -t ${task.cpus} consensus.fa ${read1.inspect()} ${read2.inspect()} | \\
      samtools sort -o ${sample_id}.${assembler}.consensus.sorted.bam
    samtools index ${sample_id}.${assembler}.consensus.sorted.bam
    """
}

process MAP_DEPLETED_READS_BWA_REFERENCE {
    tag { sample_id }
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_reference_dir}/bam", mode: 'copy', overwrite: true, pattern: "*.bam*"

    input:
    tuple val(sample_id), path(read1), path(read2), path(reference_fasta)

    output:
    tuple val(sample_id), path("${sample_id}.reference.sorted.bam"), path("${sample_id}.reference.sorted.bam.bai"), emit: mapped_bam

    script:
    """
    cp ${reference_fasta.inspect()} reference.fa
    bwa index reference.fa
    bwa mem -t ${task.cpus} reference.fa ${read1.inspect()} ${read2.inspect()} | \\
      samtools sort -o ${sample_id}.reference.sorted.bam
    samtools index ${sample_id}.reference.sorted.bam
    """
}
