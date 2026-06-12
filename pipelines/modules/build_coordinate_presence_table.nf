/*
 * Combine Liftoff, tBLASTn, and synteny signals into the coordinate-aware tables.
 *
 * Method:
 * - collects per-sample summaries from Liftoff, tBLASTn, and synteny projection
 * - emits the master presence matrix, a numeric-backing detail TSV, and the
 *   per-sample gene-order / structural-status table
 *
 * Usage:
 *   Import `BUILD_COORDINATE_PRESENCE_TABLE` after the per-sample annotation
 *   processes have completed.
 *
 */
process BUILD_COORDINATE_PRESENCE_TABLE {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_features_dir}", mode: 'copy', overwrite: true

    input:
    path(reference_features_tsv)
    path(liftoff_summaries)
    path(tblastn_summaries)
    path(synteny_feature_summaries)
    path(synteny_sample_summaries)

    output:
    path('annotation.coordinate_feature_presence.tsv'),         emit: presence_tsv
    path('annotation.coordinate_feature_presence.detail.tsv'),  emit: presence_detail_tsv
    path('annotation.gene_order.tsv'),                          emit: gene_order_tsv
    path('annotation.coordinate_feature_presence.multiqc.tsv'), emit: presence_mqc_tsv
    path('annotation.gene_order.multiqc.tsv'),                  emit: gene_order_mqc_tsv

    script:
    """
    python3 ${projectDir}/../scripts/annotation/build_coordinate_presence_table.py \\
      --reference-features ${reference_features_tsv.inspect()} \\
      --presence-tsv annotation.coordinate_feature_presence.tsv \\
      --presence-detail-tsv annotation.coordinate_feature_presence.detail.tsv \\
      --gene-order-tsv annotation.gene_order.tsv \\
      --presence-multiqc-tsv annotation.coordinate_feature_presence.multiqc.tsv \\
      --gene-order-multiqc-tsv annotation.gene_order.multiqc.tsv
    """
}
