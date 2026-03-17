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
    publishDir "${projectDir}/../${params.refdata_prep_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${projectDir}/../${params.refdata_prep_multiqc_results_dir}", mode: 'copy', pattern: "${params.refdata_prep_multiqc_report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)

    output:
    path("${params.refdata_prep_multiqc_report_name}"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "${params.refdata_prep_multiqc_report_name}" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .
    """
}
