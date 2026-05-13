/*
 * Prepare MultiQC input files for phylogenetic analysis.
 *
 * Method:
 * - generates methods and diagram HTML sections with MultiQC metadata
 * - creates output locations and software versions tables
 * - emits files for MultiQC report generation
 *
 * Usage:
 *   Import `PREPARE_PHYLOGENETIC_ANALYSIS_MULTIQC_INPUTS` to prepare report inputs.
 *
 */
process PREPARE_PHYLOGENETIC_ANALYSIS_MULTIQC_INPUTS {
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_multiqc_inputs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)

    output:
    path('phylogenetic_analysis.methods_summary.html'), emit: methods_html
    path('phylogenetic_analysis.pipeline_diagram.html'), emit: diagram_html
    path('phylogenetic_analysis.output_locations.multiqc.tsv'), emit: locations_tsv
    path('phylogenetic_analysis.software_versions.multiqc.tsv'), emit: software_versions_tsv

    script:
    """
    python3 ${projectDir}/../scripts/phylogenetic_analysis/prepare_phylogenetic_analysis_multiqc_inputs.py \
      ${methods_md.inspect()} \
      ${diagram_svg.inspect()} \
      ${"${params.phylogenetic_analysis_multiqc_results_dir}/${params.phylogenetic_analysis_multiqc_report_name}".inspect()} \
      ${"${projectDir}/../${params.phylogenetic_analysis_env}".inspect()} \
      --methods-html "phylogenetic_analysis.methods_summary.html" \
      --diagram-html "phylogenetic_analysis.pipeline_diagram.html" \
      --locations-tsv "phylogenetic_analysis.output_locations.multiqc.tsv" \
      --software-versions-tsv "phylogenetic_analysis.software_versions.multiqc.tsv"
    """
}
