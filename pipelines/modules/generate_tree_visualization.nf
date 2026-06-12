/*
 * Generate phylogenetic tree visualizations and statistics.
 *
 * Method:
 * - reads IQ-TREE output files (Newick, model selection)
 * - generates SVG and PNG tree visualizations in circular layout
 * - extracts comprehensive tree statistics
 * - classifies sequences as samples vs references (with C4 as outlier)
 *
 * Usage:
 *   Import `GENERATE_TREE_VISUALIZATION` to create tree outputs.
 *
 */
process GENERATE_TREE_VISUALIZATION {
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_results_tree_dir}", mode: 'copy', overwrite: true

    input:
    path(tree_newick)
    path(tree_iqtree)
    path(consensus_selection_tsv)
    path(aligned_fasta)
    path(trimmed_fasta)
    path(tree_ref_metadata)

    output:
    path('phylogenetic_tree.svg'), emit: tree_svg
    path('phylogenetic_tree.png'), emit: tree_png
    path('tree_statistics.tsv'), emit: tree_stats

    script:
    """
    python3 ${projectDir}/../scripts/phylogenetic_analysis/generate_tree_visualization.py \
      ${tree_newick.inspect()} \
      ${tree_iqtree.inspect()} \
      ${consensus_selection_tsv.inspect()} \
      ${aligned_fasta.inspect()} \
      ${trimmed_fasta.inspect()} \
      ${tree_ref_metadata.inspect()} \
      tree_statistics.tsv \
      phylogenetic_tree.svg \
      phylogenetic_tree.png
    """
}
