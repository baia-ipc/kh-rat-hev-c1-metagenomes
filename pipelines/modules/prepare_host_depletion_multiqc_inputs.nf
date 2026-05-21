/*
 * Prepare custom MultiQC inputs for host depletion.
 *
 * Method:
 * - creates a compact HTML methods section
 * - embeds the committed workflow diagram as a custom HTML section
 * - creates a table describing report and output locations
 * - creates a per-sample read-accounting table across rat and human removal
 * - creates a versions table for software, databases, and reference sequences
 *
 * Usage:
 *   Import `PREPARE_HOST_DEPLETION_MULTIQC_INPUTS` after all host-depletion
 *   count summaries are available.
 *
 */
process PREPARE_HOST_DEPLETION_MULTIQC_INPUTS {
    label 'host_depletion_light'
    conda "${projectDir}/../${params.host_depletion_env}"
    publishDir "${launchDir}/${params.host_depletion_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.host_depletion_metrics_dir}", mode: 'copy', overwrite: true, pattern: "host_depletion.read_accounting.tsv"

    input:
    path(methods_md)
    path(diagram_svg)
    path(reference_manifest)
    path(fastp_json)
    path(rat_counts_json)
    path(human_counts_json)

    output:
    path("host_depletion.methods_summary.html"), emit: methods_html
    path("host_depletion.pipeline_diagram.html"), emit: diagram_html
    path("host_depletion.output_locations.multiqc.tsv"), emit: locations_tsv
    path("host_depletion.read_accounting.tsv"), emit: accounting_tsv
    path("host_depletion.nucleotide_accounting.tsv"), emit: nucleotide_accounting_tsv
    path("host_depletion.software_versions.multiqc.tsv"), emit: software_versions_tsv

    script:
    """
    python3 ${projectDir}/../scripts/host_depletion/prepare_host_depletion_multiqc_inputs.py \\
      ${methods_md.inspect()} \\
      ${diagram_svg.inspect()} \\
      ${reference_manifest.inspect()} \\
      ${launchDir.inspect()} \\
      ${"${params.host_depletion_multiqc_results_dir}/${params.host_depletion_multiqc_report_name}".inspect()} \\
      ${params.host_depletion_bam_dir.inspect()} \\
      ${params.host_depletion_clean_reads_dir.inspect()} \\
      ${params.host_depletion_metrics_dir.inspect()} \\
      ${"${projectDir}/../${params.host_depletion_env}".inspect()} \\
      ${params.host_depletion_rat_reference_id.inspect()} \\
      ${params.host_depletion_human_reference_id.inspect()} \\
      --methods-html "host_depletion.methods_summary.html" \\
      --diagram-html "host_depletion.pipeline_diagram.html" \\
      --locations-tsv "host_depletion.output_locations.multiqc.tsv" \\
      --accounting-tsv "host_depletion.read_accounting.tsv" \\
      --nucleotide-accounting-tsv "host_depletion.nucleotide_accounting.tsv" \\
      --software-versions-tsv "host_depletion.software_versions.multiqc.tsv"
    """
}
