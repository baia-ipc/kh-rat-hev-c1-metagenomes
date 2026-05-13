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

    output:
    path('phylogenetic_analysis.methods_summary.html'), emit: methods_html
    path('phylogenetic_analysis.pipeline_diagram.html'), emit: diagram_html
    path('phylogenetic_analysis.output_locations.multiqc.tsv'), emit: locations_tsv
    path('phylogenetic_analysis.software_versions.multiqc.tsv'), emit: software_versions_tsv
    path('phylogenetic_analysis.filtering_stage.multiqc.tsv'), emit: filtering_table
    path('phylogenetic_analysis.alignment_metrics.multiqc.tsv'), emit: alignment_metrics_table
    path('phylogenetic_analysis.alignment_stats.multiqc.tsv'), emit: alignment_stats_table
    path('phylogenetic_analysis.alignment_stage.multiqc.tsv'), emit: alignment_table
    path('phylogenetic_analysis.trimming_metrics.multiqc.tsv'), emit: trimming_metrics_table
    path('phylogenetic_analysis.trimming_stats.multiqc.tsv'), emit: trimming_stats_table
    path('phylogenetic_analysis.tree_inference_stage.multiqc.tsv'), emit: tree_table
    path('phylogenetic_analysis.tree_taxa.multiqc.tsv'), emit: tree_taxa_table
    path('phylogenetic_analysis.tree_quality.multiqc.tsv'), emit: tree_quality_table
    path('phylogenetic_analysis.tree_summary.multiqc.tsv'), emit: tree_summary_table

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
      --methods-html "phylogenetic_analysis.methods_summary.html" \
      --diagram-html "phylogenetic_analysis.pipeline_diagram.html" \
      --locations-tsv "phylogenetic_analysis.output_locations.multiqc.tsv" \
      --software-versions-tsv "phylogenetic_analysis.software_versions.multiqc.tsv" \
      --filtering-table "phylogenetic_analysis.filtering_stage.multiqc.tsv" \
      --alignment-metrics-table "phylogenetic_analysis.alignment_metrics.multiqc.tsv" \
      --alignment-stats-table "phylogenetic_analysis.alignment_stats.multiqc.tsv" \
      --alignment-table "phylogenetic_analysis.alignment_stage.multiqc.tsv" \
      --trimming-metrics-table "phylogenetic_analysis.trimming_metrics.multiqc.tsv" \
      --trimming-stats-table "phylogenetic_analysis.trimming_stats.multiqc.tsv" \
      --tree-table "phylogenetic_analysis.tree_inference_stage.multiqc.tsv" \
      --tree-taxa-table "phylogenetic_analysis.tree_taxa.multiqc.tsv" \
      --tree-quality-table "phylogenetic_analysis.tree_quality.multiqc.tsv" \
      --tree-summary-table "phylogenetic_analysis.tree_summary.multiqc.tsv"
    """
}
