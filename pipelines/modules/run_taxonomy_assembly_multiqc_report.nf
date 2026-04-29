/*
 * Render the MultiQC report for taxonomy assembly.
 *
 * Method:
 * - stages taxonomy-assembly helper tables and report fragments
 * - runs MultiQC with the taxonomy-assembly configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_TAXONOMY_ASSEMBLY_MULTIQC_REPORT` after all taxonomy-assembly
 *   report inputs are available.
 *
 */
process RUN_TAXONOMY_ASSEMBLY_MULTIQC_REPORT {
    tag "multiqc"
    label 'taxonomy_assembly_report'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.taxonomy_assembly_multiqc_results_dir}", mode: 'copy', pattern: "${params.taxonomy_assembly_multiqc_report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)

    output:
    path("${params.taxonomy_assembly_multiqc_report_name}"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "${params.taxonomy_assembly_multiqc_report_name}" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .
    """
}
