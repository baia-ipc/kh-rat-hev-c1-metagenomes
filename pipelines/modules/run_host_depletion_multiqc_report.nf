/*
 * Render the MultiQC report for the host-depletion workflow.
 *
 * Method:
 * - stages host-depletion helper tables and report fragments
 * - runs MultiQC with the host-depletion configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_HOST_DEPLETION_MULTIQC_REPORT` after all host-depletion
 *   reporting inputs are available.
 *
 */
process RUN_HOST_DEPLETION_MULTIQC_REPORT {
    tag "multiqc"
    label 'host_depletion_report'
    conda "/home/baia/prj/hev-c1/code-test/${params.host_depletion_env}"
    publishDir "${launchDir}/${params.host_depletion_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.host_depletion_multiqc_results_dir}", mode: 'copy', pattern: "${params.host_depletion_multiqc_report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)

    output:
    path("${params.host_depletion_multiqc_report_name}"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "${params.host_depletion_multiqc_report_name}" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .
    """
}
