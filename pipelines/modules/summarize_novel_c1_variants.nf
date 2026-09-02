/*
 * Summarize novel-to-C1-references substitutions as compact, readable labels.
 *
 * Method:
 * - keeps only comparison rows not seen in any of the 36 C1 reference genomes
 * - collapses each into a short label (ref+pos+alt(amino-acid change)) and
 *   groups by sample x ORF, so the genuinely novel subset can be scanned at
 *   a glance instead of read out of the full per-substitution comparison table
 *
 * Usage:
 *   Import `SUMMARIZE_NOVEL_C1_VARIANTS` after COMPARE_ORF_VARIANTS_TO_C1_REFERENCES.
 *
 */
process SUMMARIZE_NOVEL_C1_VARIANTS {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_c1_comparison_dir}", mode: 'copy', overwrite: true

    input:
    path(comparison_tsv)

    output:
    path('unshared_c1_variants_summary.tsv'), emit: novel_summary_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/summarize_novel_c1_variants.py \\
      --comparison-tsv ${comparison_tsv.inspect()} \\
      --output-tsv "unshared_c1_variants_summary.tsv"
    """
}
