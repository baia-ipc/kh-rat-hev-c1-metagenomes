/*
 * Render a MultiQC report from staged analysis outputs.
 *
 * Method:
 * - stages the configured MultiQC inputs into one working directory
 * - runs MultiQC with the provided configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_MULTIQC_REPORT` into workflows that provide a MultiQC config
 *   file and the staged inputs to summarize.
 *
 */
process RUN_MULTIQC_REPORT {
    tag "multiqc"
    label 'refdata_report'
    conda "${projectDir}/../${params.multiqc_env}"
    publishDir "${launchDir}/${multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${multiqc_results_dir}", mode: 'copy', pattern: "${report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)
    val(multiqc_outs_dir)
    val(multiqc_results_dir)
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
