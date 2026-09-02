/*
 * Compare sample ORF substitutions against known HEV-C1 reference diversity.
 *
 * Method:
 * - looks up each sample substitution against the C1 reference-panel
 *   substitution table, reporting how many (and which) reference genomes
 *   already carry that exact nucleotide change
 *
 * Usage:
 *   Import `COMPARE_ORF_VARIANTS_TO_C1_REFERENCES` after both the sample and
 *   C1-reference-panel substitution tables have been aggregated.
 *
 */
process COMPARE_ORF_VARIANTS_TO_C1_REFERENCES {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_c1_comparison_dir}", mode: 'copy', overwrite: true

    input:
    path(sample_variants_tsv, stageAs: 'sample_orf_variants.tsv')
    path(reference_variants_tsv, stageAs: 'c1_reference_orf_variants.tsv')

    output:
    path('sample_vs_c1_reference_comparison.tsv'), emit: comparison_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/compare_orf_variants_to_c1_references.py \\
      --sample-variants ${sample_variants_tsv.inspect()} \\
      --reference-variants ${reference_variants_tsv.inspect()} \\
      --output-tsv "sample_vs_c1_reference_comparison.tsv"
    """
}
