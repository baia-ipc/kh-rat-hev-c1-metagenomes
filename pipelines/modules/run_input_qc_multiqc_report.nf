/*
 * Render the MultiQC report for the input-QC workflow.
 *
 * Method:
 * - stages FastQC, fastp, and custom MultiQC inputs together
 * - runs MultiQC with the input-QC configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_INPUT_QC_MULTIQC_REPORT` after all QC artifacts and helper
 *   tables are available.
 *
 */
process RUN_INPUT_QC_MULTIQC_REPORT {
    tag "multiqc"
    label 'input_qc_report'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.input_qc_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.input_qc_multiqc_results_dir}", mode: 'copy', pattern: "${params.input_qc_multiqc_report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)

    output:
    path("${params.input_qc_multiqc_report_name}"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "${params.input_qc_multiqc_report_name}" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .
    """
}
