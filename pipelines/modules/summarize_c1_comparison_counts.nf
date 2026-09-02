/*
 * Summarize sample-vs-C1-reference comparison counts per sample x ORF.
 *
 * Method:
 * - groups the comparison table by (run, sample, gene) and counts total,
 *   shared-with-a-C1-reference, and novel substitutions
 *
 * Usage:
 *   Import `SUMMARIZE_C1_COMPARISON_COUNTS` after COMPARE_ORF_VARIANTS_TO_C1_REFERENCES.
 *
 */
process SUMMARIZE_C1_COMPARISON_COUNTS {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_c1_comparison_dir}", mode: 'copy', overwrite: true

    input:
    path(comparison_tsv)

    output:
    path('samples_vs_c1_variants_summary.tsv'), emit: comparison_counts_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/summarize_c1_comparison_counts.py \\
      --comparison-tsv ${comparison_tsv.inspect()} \\
      --output-tsv "samples_vs_c1_variants_summary.tsv"
    """
}
