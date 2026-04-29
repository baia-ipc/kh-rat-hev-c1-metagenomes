/*
 * Prepare MultiQC helper files for the refdata-preparation workflow.
 *
 * Method:
 * - reads the methods paragraph for the workflow
 * - embeds the committed workflow diagram as a custom HTML section
 * - creates a custom HTML section for MultiQC
 * - creates a table describing the repository-relative output locations
 * - creates a table describing software, database, and reference versions
 *
 * Usage:
 *   Import `PREPARE_REFDATA_PREP_MULTIQC_INPUTS` after the refdata inventory
 *   has been created.
 *
 */
process PREPARE_REFDATA_PREP_MULTIQC_INPUTS {
    label 'refdata_report'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.refdata_prep_multiqc_outs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(inventory_tsv)

    output:
    path("refdata_prep.methods_summary.html"), emit: methods_html
    path("refdata_prep.pipeline_diagram.html"), emit: diagram_html
    path("refdata_prep.output_locations.multiqc.tsv"), emit: locations_tsv
    path("refdata_prep.software_versions.multiqc.tsv"), emit: software_versions_tsv

    script:
    """
    python3 ${projectDir}/../scripts/refdata_preparation/prepare_refdata_prep_multiqc_inputs.py \\
      ${methods_md.inspect()} \\
      ${diagram_svg.inspect()} \\
      ${inventory_tsv.inspect()} \\
      ${params.refdata_dir.inspect()} \\
      ${params.refdata_prep_download_metadata_dir.inspect()} \\
      ${params.refdata_prep_validation_dir.inspect()} \\
      ${params.refdata_prep_inventory_dir.inspect()} \\
      ${"${params.refdata_prep_multiqc_results_dir}/${params.refdata_prep_multiqc_report_name}".inspect()} \\
      ${"${projectDir}/../${params.multiqc_env}".inspect()} \\
      --methods-html "refdata_prep.methods_summary.html" \\
      --diagram-html "refdata_prep.pipeline_diagram.html" \\
      --locations-tsv "refdata_prep.output_locations.multiqc.tsv" \\
      --software-versions-tsv "refdata_prep.software_versions.multiqc.tsv"
    """
}
