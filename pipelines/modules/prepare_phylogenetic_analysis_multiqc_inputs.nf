/*
 * Prepare comprehensive MultiQC input files for phylogenetic analysis.
 *
 * Method:
 * - generates methods and diagram HTML sections with MultiQC metadata
 * - extracts statistics from each pipeline stage (filtering, alignment, trimming, tree inference)
 * - creates tables with tool information and results metrics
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
    path(consensus_selection_tsv)
    path(alignment_fasta)
    path(trimmed_fasta)
    path(tree_iqtree)
    path(tree_splits_nex)
    path(tree_treefile)
    path(tree_ref_metadata)
    path(tree_svg)
    path(tree_png)

    output:
    path('phylogenetic_analysis.methods_summary.html'), emit: methods_html
    path('phylogenetic_analysis.pipeline_diagram.html'), emit: diagram_html
    path('phylogenetic_analysis.software_versions.multiqc.tsv'), emit: software_versions_tsv
    path('phylogenetic_analysis.filtering_stage.multiqc.tsv'), emit: filtering_table
    path('phylogenetic_analysis.alignment_stage.multiqc.tsv'), emit: alignment_table
    path('phylogenetic_analysis.trimming_stage.multiqc.tsv'), emit: trimming_table
    path('phylogenetic_analysis.tree_summary.multiqc.tsv'), emit: tree_summary_table
    path('phylogenetic_tree.svg'), emit: tree_svg
    path('phylogenetic_tree.png'), emit: tree_png

    script:
    """
    python3 ${projectDir}/../scripts/phylogenetic_analysis/prepare_phylogenetic_analysis_multiqc_inputs.py \
      ${methods_md.inspect()} \
      ${diagram_svg.inspect()} \
      ${"${params.phylogenetic_analysis_multiqc_results_dir}/${params.phylogenetic_analysis_multiqc_report_name}".inspect()} \
      ${"${projectDir}/../${params.phylogenetic_analysis_env}".inspect()} \
      ${consensus_selection_tsv.inspect()} \
      ${alignment_fasta.inspect()} \
      ${trimmed_fasta.inspect()} \
      ${tree_iqtree.inspect()} \
      ${tree_splits_nex.inspect()} \
      ${tree_treefile.inspect()} \
      ${tree_ref_metadata.inspect()} \
      --methods-html "phylogenetic_analysis.methods_summary.html" \
      --diagram-html "phylogenetic_analysis.pipeline_diagram.html" \
      --software-versions-tsv "phylogenetic_analysis.software_versions.multiqc.tsv" \
      --filtering-table "phylogenetic_analysis.filtering_stage.multiqc.tsv" \
      --alignment-table "phylogenetic_analysis.alignment_stage.multiqc.tsv" \
      --trimming-table "phylogenetic_analysis.trimming_stage.multiqc.tsv" \
      --tree-summary-table "phylogenetic_analysis.tree_summary.multiqc.tsv"
    if [ -f "${tree_svg}" ] && [ "${tree_svg}" != "phylogenetic_tree.svg" ]; then
      cp "${tree_svg}" phylogenetic_tree.svg
    fi
    if [ -f "${tree_png}" ] && [ "${tree_png}" != "phylogenetic_tree.png" ]; then
      cp "${tree_png}" phylogenetic_tree.png
    fi
    """
}
