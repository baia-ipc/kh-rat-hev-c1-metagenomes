/*
 * Collate per-sample Prokka annotations into a feature presence matrix.
 *
 * Method:
 * - reads the HEV-C1 reference features TSV (columns of the matrix)
 * - scans every per-sample Prokka GFF for CDS features
 * - marks `X` in the matrix when a sample contains a CDS labelled with the
 *   reference gene name (case-insensitive, gene/Name/product attribute order)
 * - emits both the full presence TSV and a per-sample annotation summary
 *
 * Usage:
 *   Import `BUILD_FEATURE_PRESENCE_TABLE` after all per-sample Prokka runs
 *   have been collected.
 *
 */
process BUILD_FEATURE_PRESENCE_TABLE {
    label 'annotation_light'
    conda "${projectDir}/../${params.annotation_env}"
    publishDir "${launchDir}/${params.annotation_features_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.annotation_results_dir}", mode: 'copy', overwrite: true, pattern: "annotation.feature_presence.tsv"
    publishDir "${launchDir}/${params.annotation_results_dir}", mode: 'copy', overwrite: true, pattern: "annotation.per_sample_summary.tsv"

    input:
    path(reference_features_tsv)
    path(prokka_gffs)

    output:
    path('annotation.feature_presence.tsv'),           emit: feature_presence_tsv
    path('annotation.per_sample_summary.tsv'),         emit: per_sample_summary_tsv
    path('annotation.feature_presence.multiqc.tsv'),   emit: feature_presence_mqc_tsv
    path('annotation.per_sample_summary.multiqc.tsv'), emit: per_sample_summary_mqc_tsv

    script:
    def gffArgs = prokka_gffs.collect { it.inspect() }.join(' ')
    """
    python3 ${projectDir}/../scripts/annotation/build_feature_presence_table.py \\
      --reference-features ${reference_features_tsv.inspect()} \\
      --gff ${gffArgs} \\
      --presence-tsv annotation.feature_presence.tsv \\
      --presence-multiqc-tsv annotation.feature_presence.multiqc.tsv \\
      --per-sample-tsv annotation.per_sample_summary.tsv \\
      --per-sample-multiqc-tsv annotation.per_sample_summary.multiqc.tsv \\
      --match-mode ${params.annotation_match_mode}
    """
}
