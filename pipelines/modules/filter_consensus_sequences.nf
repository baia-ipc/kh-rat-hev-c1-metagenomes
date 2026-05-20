/*
 * Filter consensus sequences by quality metrics.
 *
 * Method:
 * - reads selected candidates TSV from assembly stage
 * - filters by depth, N content, and coverage thresholds
 * - emits filtered consensus FASTA and selection summary
 *
 * Usage:
 *   Import `FILTER_CONSENSUS_SEQUENCES` to select high-quality consensus.
 *
 */
process FILTER_CONSENSUS_SEQUENCES {
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_filtering_dir}", mode: 'copy', overwrite: true

    input:
    path(selected_candidates_tsv)

    output:
    path('filtered_consensus.fasta'), emit: consensus_fasta
    path('consensus_selection.tsv'), emit: selection_tsv

    script:
    def publishDir = new File("${launchDir}/${params.phylogenetic_analysis_filtering_dir}").getAbsolutePath()
    def runRoot = publishDir.replaceAll("/outs/.*", "")
    """
    python3 ${projectDir}/../scripts/phylogenetic_analysis/filter_consensus_sequences.py \\
      ${selected_candidates_tsv.inspect()} \\
      ${runRoot.inspect()} \\
      --output-fasta filtered_consensus.fasta \\
      --selection-summary consensus_selection.tsv \\
      --min-depth ${params.phylogenetic_analysis_min_depth} \\
      --max-n-pct ${params.phylogenetic_analysis_max_n_pct} \\
      --min-coverage-pct ${params.phylogenetic_analysis_min_coverage_pct}
    """
}
