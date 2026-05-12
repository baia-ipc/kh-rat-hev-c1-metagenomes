/*
 * Render MultiQC report for phylogenetic analysis.
 *
 * Method:
 * - stages the configured MultiQC inputs into one working directory
 * - runs MultiQC with the provided configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT` into phylogenetic workflows.
 *
 */
process RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT {
    tag "multiqc"
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.multiqc_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_multiqc_inputs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/reports", mode: 'copy', pattern: "*.html", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)

    output:
    path("6_phylogenetic_analysis.multiqc.html"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "6_phylogenetic_analysis.multiqc.html" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .
    """
}
