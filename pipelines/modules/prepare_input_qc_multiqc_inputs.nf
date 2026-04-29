/*
 * Prepare custom MultiQC inputs for the input-QC workflow.
 *
 * Method:
 * - creates a compact HTML methods section
 * - embeds the committed workflow diagram as a custom HTML section
 * - creates a table describing report and output locations
 * - creates a per-sample before/after filtering summary from fastp JSON files
 * - creates a software-versions table for the workflow report
 *
 * Usage:
 *   Import `PREPARE_INPUT_QC_MULTIQC_INPUTS` after the fastp JSON outputs are
 *   available.
 *
 */
process PREPARE_INPUT_QC_MULTIQC_INPUTS {
    label 'input_qc_light'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.input_qc_multiqc_outs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(fastp_json)

    output:
    path("input_qc.methods_summary.html"), emit: methods_html
    path("input_qc.pipeline_diagram.html"), emit: diagram_html
    path("input_qc.output_locations.multiqc.tsv"), emit: locations_tsv
    path("input_qc.filtering_summary.multiqc.tsv"), emit: filtering_summary_tsv
    path("input_qc.software_versions.multiqc.tsv"), emit: software_versions_tsv

    script:
    def fastpArgs = fastp_json.collect { it.toString().inspect() }.join(' ')
    """
    python3 ${projectDir}/../scripts/input_qc/prepare_input_qc_multiqc_inputs.py \\
      ${methods_md.inspect()} \\
      ${diagram_svg.inspect()} \\
      ${"${params.input_qc_multiqc_results_dir}/${params.input_qc_multiqc_report_name}".inspect()} \\
      ${params.input_qc_fastqc_dir.inspect()} \\
      ${params.input_qc_trimmed_dir.inspect()} \\
      ${params.input_qc_metrics_dir.inspect()} \\
      ${"${projectDir}/../${params.input_qc_env}".inspect()} \\
      ${fastpArgs} \\
      --methods-html "input_qc.methods_summary.html" \\
      --diagram-html "input_qc.pipeline_diagram.html" \\
      --locations-tsv "input_qc.output_locations.multiqc.tsv" \\
      --filtering-summary-tsv "input_qc.filtering_summary.multiqc.tsv" \\
      --software-versions-tsv "input_qc.software_versions.multiqc.tsv"
    """
}
