/*
 * Render a MultiQC report for variant analysis.
 *
 * Method:
 * - stages the configured MultiQC inputs into one working directory
 * - runs MultiQC with the provided configuration
 *
 * Usage:
 *   Import `RUN_VARIANT_ANALYSIS_MULTIQC_REPORT` after
 *   PREPARE_VARIANT_ANALYSIS_MULTIQC_INPUTS.
 *
 */
process RUN_VARIANT_ANALYSIS_MULTIQC_REPORT {
    tag "multiqc"
    label 'variant_analysis_report'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.variant_analysis_multiqc_results_dir}", mode: 'copy', pattern: "${report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)
    val(report_name)

    output:
    path("${report_name}"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "${report_name}" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .
    """
}
