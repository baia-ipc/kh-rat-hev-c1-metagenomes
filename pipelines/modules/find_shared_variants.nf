/*
 * Find the ORF substitutions and indels carried by every sample in the cohort.
 *
 * Method:
 * - keeps variants whose carrier set equals all samples present in the
 *   combined tables, and counts them per gene x consequence
 *
 * Usage:
 *   Import `FIND_SHARED_VARIANTS` after AGGREGATE_ORF_VARIANTS.
 *
 */
process FIND_SHARED_VARIANTS {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_aggregate_dir}", mode: 'copy', overwrite: true

    input:
    path(variants_tsv)
    path(indels_tsv)

    output:
    path('shared_across_all_samples.tsv'), emit: shared_tsv
    path('shared_across_all_samples_summary.tsv'), emit: shared_summary_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/find_shared_variants.py \\
      --variants-tsv ${variants_tsv.inspect()} \\
      --indels-tsv ${indels_tsv.inspect()} \\
      --output-tsv shared_across_all_samples.tsv \\
      --summary-tsv shared_across_all_samples_summary.tsv
    """
}
