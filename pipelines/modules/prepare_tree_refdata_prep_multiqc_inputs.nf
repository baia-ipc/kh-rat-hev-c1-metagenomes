/*
 * Prepare MultiQC helper files for the tree-refdata-preparation workflow.
 *
 * Method:
 * - reads the methods paragraph for the workflow
 * - embeds the committed workflow diagram as a custom HTML section
 * - creates a custom HTML section for MultiQC
 * - creates a table describing the repository-relative output locations
 * - creates a table describing software, database, and reference versions
 *
 * Usage:
 *   Import `PREPARE_TREE_REFDATA_PREP_MULTIQC_INPUTS` after the refdata inventory
 *   has been created.
 *
 */
process PREPARE_TREE_REFDATA_PREP_MULTIQC_INPUTS {
    label 'tree_refdata_report'
    conda "${projectDir}/../${params.input_qc_env}"
    publishDir "${launchDir}/${params.tree_refdata_prep_multiqc_outs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(inventory_tsv)

    output:
    path("tree_refdata_prep.methods_summary.html"), emit: methods_html
    path("tree_refdata_prep.pipeline_diagram.html"), emit: diagram_html
    path("tree_refdata_prep.output_locations.multiqc.tsv"), emit: locations_tsv
    path("tree_refdata_prep.software_versions.multiqc.tsv"), emit: software_versions_tsv

    script:
    """
    python3 ${projectDir}/../scripts/refdata_preparation/prepare_refdata_prep_multiqc_inputs.py \\
      ${methods_md.inspect()} \\
      ${diagram_svg.inspect()} \\
      ${inventory_tsv.inspect()} \\
      ${params.tree_refdata_dir.inspect()} \\
      ${params.tree_refdata_prep_download_metadata_dir.inspect()} \\
      ${params.tree_refdata_prep_validation_dir.inspect()} \\
      ${params.tree_refdata_prep_inventory_dir.inspect()} \\
      ${"${params.tree_refdata_prep_multiqc_results_dir}/${params.tree_refdata_prep_multiqc_report_name}".inspect()} \\
      ${"${projectDir}/../${params.multiqc_env}".inspect()} \\
      --methods-html "tree_refdata_prep.methods_summary.html" \\
      --diagram-html "tree_refdata_prep.pipeline_diagram.html" \\
      --locations-tsv "tree_refdata_prep.output_locations.multiqc.tsv" \\
      --software-versions-tsv "tree_refdata_prep.software_versions.multiqc.tsv"
    """
}
