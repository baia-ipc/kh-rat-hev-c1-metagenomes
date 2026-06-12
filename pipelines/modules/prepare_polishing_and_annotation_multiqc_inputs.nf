/*
 * Prepare MultiQC inputs for the annotation workflow.
 *
 * Method:
 * - wraps the methods Markdown and SVG diagram with MultiQC custom_data HTML headers
 * - emits a software-versions TSV with reference accession and feature count
 * - stages the feature-presence and per-sample summary TSVs under MultiQC-discoverable names
 *
 * Usage:
 *   Import `PREPARE_POLISHING_AND_ANNOTATION_MULTIQC_INPUTS` after the feature presence table has
 *   been built.
 *
 */
process PREPARE_POLISHING_AND_ANNOTATION_MULTIQC_INPUTS {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_multiqc_inputs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(reference_features_tsv)
    path(feature_presence_tsv)
    path(per_sample_summary_tsv)
    path(coordinate_presence_tsv)
    path(gene_order_tsv)

    output:
    path('annotation.methods_summary.html'),                     emit: methods_html
    path('annotation.pipeline_diagram.html'),                    emit: diagram_html
    path('annotation.software_versions.multiqc.tsv'),            emit: software_versions_tsv
    path('annotation.feature_presence.multiqc.tsv'),             emit: feature_presence_mqc_tsv
    path('annotation.per_sample_summary.multiqc.tsv'),           emit: per_sample_summary_mqc_tsv
    path('annotation.coordinate_feature_presence.multiqc.tsv'),  emit: coordinate_presence_mqc_tsv
    path('annotation.gene_order.multiqc.tsv'),                   emit: gene_order_mqc_tsv

    script:
    """
    python3 ${projectDir}/../scripts/annotation/prepare_polishing_and_annotation_multiqc_inputs.py \\
      ${methods_md.inspect()} \\
      ${diagram_svg.inspect()} \\
      ${"${projectDir}/../${params.polishing_and_annotation_env}".inspect()} \\
      ${params.polishing_and_annotation_reference_accession.inspect()} \\
      ${reference_features_tsv.inspect()} \\
      ${feature_presence_tsv.inspect()} \\
      ${per_sample_summary_tsv.inspect()} \\
      ${coordinate_presence_tsv.inspect()} \\
      ${gene_order_tsv.inspect()} \\
      --methods-html annotation.methods_summary.html \\
      --diagram-html annotation.pipeline_diagram.html \\
      --software-versions-tsv annotation.software_versions.multiqc.tsv \\
      --feature-presence-out annotation.feature_presence.multiqc.tsv \\
      --per-sample-summary-out annotation.per_sample_summary.multiqc.tsv \\
      --coordinate-presence-out annotation.coordinate_feature_presence.multiqc.tsv \\
      --gene-order-out annotation.gene_order.multiqc.tsv
    """
}
