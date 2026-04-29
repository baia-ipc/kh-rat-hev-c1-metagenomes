/*
 * Run FastQC on paired reads for one input-QC stage.
 *
 * Method:
 * - runs FastQC on both mates of a paired-end sample
 * - publishes the FastQC HTML and ZIP artifacts under the configured stage
 * - emits the ZIP outputs for downstream MultiQC aggregation
 *
 * Usage:
 *   Import `FASTQC_READS` into workflows that provide paired reads and a stage
 *   label such as `raw` or `filtered`.
 *
 */
process FASTQC_READS {
    tag { "${sample_id}:${stage}" }
    label 'input_qc_tool'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir { "${launchDir}/${params.input_qc_fastqc_dir}/${stage}" }, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(read1), path(read2), val(stage)

    output:
    path("*_fastqc.zip"), emit: fastqc_zip
    path("*_fastqc.html"), emit: fastqc_html

    script:
    """
    fastqc --threads ${task.cpus} --outdir . "${read1}" "${read2}"
    """
}
