/*
 * Remove host-matching read pairs after BWA mapping.
 *
 * Method:
 * - maps paired reads against the staged host reference with BWA MEM
 * - keeps only pairs where both mates remain unmapped
 * - emits the audit BAM, non-host FASTQs, and per-stage count summaries
 *
 * Usage:
 *   Import `FILTER_HOST_READS` for one host-depletion stage such as rat or
 *   human removal.
 *
 */
process FILTER_HOST_READS {
    tag { "${sample_id}:${stage_label}" }
    label 'host_depletion_tool'
    conda "/home/baia/prj/hev-c1/code-test/${params.host_depletion_env}"
    publishDir { "${launchDir}/${params.host_depletion_bam_dir}/${stage_label}" }, mode: 'copy', overwrite: true, pattern: "*.sorted.bam"
    publishDir { "${launchDir}/${params.host_depletion_bam_dir}/${stage_label}" }, mode: 'copy', overwrite: true, pattern: "*.sorted.bam.bai"
    publishDir { "${launchDir}/${params.host_depletion_clean_reads_dir}/${stage_label}" }, mode: 'copy', overwrite: true, pattern: "*.nonhost.R*.fastq.gz"
    publishDir "${launchDir}/${params.host_depletion_host_depleted_reads_results_dir}", mode: 'copy', overwrite: true, pattern: "*.nonhost.R*.fastq.gz", saveAs: { filename ->
        stage_label == 'human' ? filename.replace('.human.nonhost.', '.host_depleted.') : null
    }
    publishDir "${launchDir}/${params.host_depletion_metrics_dir}", mode: 'copy', overwrite: true, pattern: "*.counts.json"
    publishDir "${launchDir}/${params.host_depletion_metrics_dir}", mode: 'copy', overwrite: true, pattern: "*.flagstat.tsv"

    input:
    tuple val(sample_id), path(read1), path(read2), val(stage_label), val(reference_meta), path(reference_bundle)

    output:
    tuple val(sample_id), path("${sample_id}.${stage_label}.nonhost.R1.fastq.gz"), path("${sample_id}.${stage_label}.nonhost.R2.fastq.gz"), emit: nonhost_reads
    path("${sample_id}.${stage_label}.counts.json"), emit: counts_json
    path("${sample_id}.${stage_label}.flagstat.tsv"), emit: flagstat_tsv

    script:
    def referenceFasta = reference_bundle.find { it.name.endsWith('.fa') }
    if (!referenceFasta) {
        error("Reference FASTA was not staged for `${reference_meta.reference_id}`.")
    }
    """
    bwa mem -t ${task.cpus} "${referenceFasta}" "${read1}" "${read2}" \\
      | samtools view -u -@ ${task.cpus} -o "${sample_id}.${stage_label}.bam" -

    samtools sort -@ ${task.cpus} -o "${sample_id}.${stage_label}.sorted.bam" "${sample_id}.${stage_label}.bam"
    samtools index "${sample_id}.${stage_label}.sorted.bam"
    samtools flagstat -O tsv "${sample_id}.${stage_label}.sorted.bam" > "${sample_id}.${stage_label}.flagstat.tsv"

    total_records=\$(samtools view -c -F 2304 "${sample_id}.${stage_label}.sorted.bam")
    retained_records=\$(samtools view -c -f 12 -F 2304 "${sample_id}.${stage_label}.sorted.bam")

    samtools collate -u -O "${sample_id}.${stage_label}.bam" "${sample_id}.${stage_label}.collated" \\
      | samtools fastq \\
          -@ ${task.cpus} \\
          -n \\
          -f 12 \\
          -F 2304 \\
          -0 /dev/null \\
          -s /dev/null \\
          -1 "${sample_id}.${stage_label}.nonhost.R1.fastq" \\
          -2 "${sample_id}.${stage_label}.nonhost.R2.fastq" \\
          -

    gzip -f "${sample_id}.${stage_label}.nonhost.R1.fastq"
    gzip -f "${sample_id}.${stage_label}.nonhost.R2.fastq"

    python3 ${projectDir}/../scripts/host_depletion/summarize_host_filter_stage.py \\
      ${sample_id.inspect()} \\
      ${stage_label.inspect()} \\
      ${reference_meta.reference_id.inspect()} \\
      ${reference_meta.organism.inspect()} \\
      "${sample_id}.${stage_label}.sorted.bam" \\
      "\$total_records" \\
      "\$retained_records" \\
      --output-json "${sample_id}.${stage_label}.counts.json"
    """
}
