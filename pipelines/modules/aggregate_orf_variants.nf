/*
 * Concatenate per-sample ORF variant/indel tables into two combined tables.
 *
 * Method:
 * - each input list shares one schema (the per-sample outputs of
 *   CALL_ORF_VARIANTS), so this just appends rows, header written once
 *
 * Usage:
 *   Import `AGGREGATE_ORF_VARIANTS` once all per-sample CALL_ORF_VARIANTS
 *   runs have been collected.
 *
 */
process AGGREGATE_ORF_VARIANTS {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_aggregate_dir}", mode: 'copy', overwrite: true

    input:
    path(variant_tsvs)
    path(indel_tsvs)

    output:
    path('orf_variants.tsv'), emit: variants_tsv
    path('orf_indels.tsv'), emit: indels_tsv

    script:
    def variantArgs = variant_tsvs.collect { it.inspect() }.join(' ')
    def indelArgs = indel_tsvs.collect { it.inspect() }.join(' ')
    """
    python3 ${projectDir}/../scripts/variant_analysis/aggregate_orf_variants.py \\
      --output-tsv orf_variants.tsv \\
      ${variantArgs}

    python3 ${projectDir}/../scripts/variant_analysis/aggregate_orf_variants.py \\
      --output-tsv orf_indels.tsv \\
      ${indelArgs}
    """
}
