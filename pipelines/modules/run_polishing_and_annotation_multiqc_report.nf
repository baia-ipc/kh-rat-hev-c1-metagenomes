/*
 * Render a MultiQC report for the annotation workflow.
 *
 * Method:
 * - stages the configured MultiQC inputs into one working directory
 * - runs MultiQC with the provided configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_POLISHING_AND_ANNOTATION_MULTIQC_REPORT` into the annotation workflow.
 *
 */
process RUN_POLISHING_AND_ANNOTATION_MULTIQC_REPORT {
    tag "multiqc"
    label 'polishing_and_annotation_report'
    conda "${projectDir}/../${params.multiqc_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.polishing_and_annotation_multiqc_results_dir}", mode: 'copy', pattern: "${report_name}", overwrite: true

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
