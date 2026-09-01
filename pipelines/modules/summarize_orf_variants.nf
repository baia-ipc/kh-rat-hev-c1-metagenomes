/*
 * Collapse the combined variant/indel tables into one row per sample x ORF.
 *
 * Method:
 * - counts substitutions by consequence and indels by type/flag per
 *   (sample, gene), so a reviewer can scan for unusual samples without
 *   reading every individual row
 *
 * Usage:
 *   Import `SUMMARIZE_ORF_VARIANTS` after AGGREGATE_ORF_VARIANTS.
 *
 */
process SUMMARIZE_ORF_VARIANTS {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_summary_dir}", mode: 'copy', overwrite: true

    input:
    path(variants_tsv)
    path(indels_tsv)

    output:
    path('orf_variants_summary.tsv'), emit: summary_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/summarize_orf_variants.py \\
      --variants-tsv ${variants_tsv.inspect()} \\
      --indels-tsv ${indels_tsv.inspect()} \\
      --output-tsv orf_variants_summary.tsv
    """
}
