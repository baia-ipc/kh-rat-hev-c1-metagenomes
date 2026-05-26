/*
 * Map host-depleted reads to consensus or reference using bowtie2.
 *
 * Method:
 * - maps paired-end reads to indexed reference with bowtie2
 * - sorts and indexes the resulting BAM file
 *
 * Usage:
 *   Import `MAP_DEPLETED_READS_BOWTIE2_CONSENSUS` for consensus mapping
 *   Import `MAP_DEPLETED_READS_BOWTIE2_REFERENCE` for reference mapping
 *
 */

process MAP_DEPLETED_READS_BOWTIE2_CONSENSUS {
    tag { sample_id }
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_consensus_dir}/bam", mode: 'copy', overwrite: true, pattern: "*.bam*"

    input:
    tuple val(sample_id), val(assembler), path(read1), path(read2), path(index_files)

    output:
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.consensus.sorted.bam"), path("${sample_id}.${assembler}.consensus.sorted.bam.bai"), emit: mapped_bam

    script:
    def indexPrefix = index_files[0].toString().replaceAll(/\.\d+\.bt2$/, '')
    """
    bowtie2 -x ${indexPrefix.inspect()} -1 ${read1.inspect()} -2 ${read2.inspect()} -p ${task.cpus} | \\
      samtools sort -o ${sample_id}.${assembler}.consensus.sorted.bam
    samtools index ${sample_id}.${assembler}.consensus.sorted.bam
    """
}

process MAP_DEPLETED_READS_BOWTIE2_REFERENCE {
    tag { sample_id }
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_reference_dir}/bam", mode: 'copy', overwrite: true, pattern: "*.bam*"

    input:
    tuple val(sample_id), path(read1), path(read2), path(index_files)

    output:
    tuple val(sample_id), path("${sample_id}.reference.sorted.bam"), path("${sample_id}.reference.sorted.bam.bai"), emit: mapped_bam

    script:
    def indexPrefix = index_files[0].toString().replaceAll(/\.rev\.\d+\.bt2$|(?<!\.)(\.\d+\.bt2)$/, '')
    """
    bowtie2 -x ${indexPrefix.inspect()} -1 ${read1.inspect()} -2 ${read2.inspect()} -p ${task.cpus} | \\
      samtools sort -o ${sample_id}.reference.sorted.bam
    samtools index ${sample_id}.reference.sorted.bam
    """
}
