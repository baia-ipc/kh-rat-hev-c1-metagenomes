/*
 * Filter and trim paired reads with fastp.
 *
 * Method:
 * - runs paired-end adapter detection and quality filtering
 * - applies the configured length and quality thresholds
 * - emits filtered reads plus fastp JSON and HTML reports
 *
 * Usage:
 *   Import `FASTP_FILTER_READS` into workflows that provide paired-end FASTQ
 *   inputs from the validated sample manifest.
 *
 */
process FASTP_FILTER_READS {
    tag { sample_id }
    label 'input_qc_tool'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.input_qc_trimmed_dir}", mode: 'copy', overwrite: true, pattern: "*.trimmed.fastq.gz"
    publishDir "${launchDir}/${params.input_qc_trimmed_results_dir}", mode: 'copy', overwrite: true, pattern: "*.trimmed.fastq.gz"
    publishDir "${launchDir}/${params.input_qc_metrics_dir}", mode: 'copy', overwrite: true, pattern: "*.fastp.json"
    publishDir "${launchDir}/${params.input_qc_metrics_dir}", mode: 'copy', overwrite: true, pattern: "*.fastp.html"

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    tuple val(sample_id), path("${sample_id}.R1.trimmed.fastq.gz"), path("${sample_id}.R2.trimmed.fastq.gz"), emit: trimmed_reads
    path("${sample_id}.fastp.json"), emit: fastp_json
    path("${sample_id}.fastp.html"), emit: fastp_html

    script:
    def polyGFlag = params.input_qc_trim_poly_g ? '--trim_poly_g' : ''
    def adapterFlag = params.input_qc_detect_adapter_for_pe ? '--detect_adapter_for_pe' : ''
    """
    fastp \\
      --in1 "${read1}" \\
      --in2 "${read2}" \\
      --out1 "${sample_id}.R1.trimmed.fastq.gz" \\
      --out2 "${sample_id}.R2.trimmed.fastq.gz" \\
      --json "${sample_id}.fastp.json" \\
      --html "${sample_id}.fastp.html" \\
      --qualified_quality_phred ${params.input_qc_quality_cutoff} \\
      --length_required ${params.input_qc_min_length} \\
      ${adapterFlag} \\
      ${polyGFlag} \\
      --thread ${task.cpus}
    """
}
