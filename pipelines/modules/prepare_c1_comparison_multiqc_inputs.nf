/*
 * Prepare MultiQC input files for the combined variant-analysis report,
 * including the C1-reference comparison tables.
 *
 * Method:
 * - same methods/diagram/software-versions handling as
 *   PREPARE_VARIANT_ANALYSIS_MULTIQC_INPUTS
 * - rewrites Phase 1's three tables PLUS the two C1-comparison summary
 *   tables, each with a synthesized unique "Sample" key column, so the
 *   report regenerated here (overwriting Phase 1's report-only-content
 *   version) includes both phases in one file
 *
 * Usage:
 *   Import `PREPARE_C1_COMPARISON_MULTIQC_INPUTS` once, after both Phase 1's
 *   aggregated tables and Phase 2's comparison summaries exist.
 *
 */
process PREPARE_C1_COMPARISON_MULTIQC_INPUTS {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_multiqc_inputs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(env_yml)
    path(variants_tsv)
    path(indels_tsv)
    path(summary_tsv)
    path(c1_summary_tsv)
    path(unshared_tsv)
    path(shared_tsv)
    path(shared_summary_tsv)
    path(c1_per_reference_tsv)
    path(vs_c1_tsvs)
    path(shared_aa_tsv)

    output:
    path('variant_analysis.methods_summary.html'), emit: methods_html
    path('variant_analysis.pipeline_diagram.html'), emit: diagram_html
    path('variant_analysis.software_versions.multiqc.tsv'), emit: software_versions_tsv
    path('orf_variants.multiqc.tsv'), emit: variants_mqc_tsv
    path('orf_indels.multiqc.tsv'), emit: indels_mqc_tsv
    path('orf_variants_summary.multiqc.tsv'), emit: summary_mqc_tsv
    path('samples_vs_c1_variants_summary.multiqc.tsv'), emit: c1_summary_mqc_tsv
    path('unshared_c1_variants_summary.multiqc.tsv'), emit: unshared_mqc_tsv
    path('shared_across_all_samples.multiqc.tsv'), emit: shared_mqc_tsv
    path('shared_across_all_samples_summary.multiqc.tsv'), emit: shared_summary_mqc_tsv
    path('shared_vs_c1_per_reference.multiqc.tsv'), emit: c1_per_reference_mqc_tsv
    path('shared_vs_c1_matrix.multiqc.tsv'), emit: vs_c1_matrix_mqc_tsv
    path('shared_missense_aa_matrix.multiqc.tsv'), emit: shared_aa_mqc_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/prepare_variant_analysis_multiqc_inputs.py \\
      ${methods_md.inspect()} \\
      ${diagram_svg.inspect()} \\
      ${env_yml.inspect()} \\
      --methods-html "variant_analysis.methods_summary.html" \\
      --diagram-html "variant_analysis.pipeline_diagram.html" \\
      --software-versions-tsv "variant_analysis.software_versions.multiqc.tsv" \\
      --variants-tsv ${variants_tsv.inspect()} --variants-out "orf_variants.multiqc.tsv" \\
      --indels-tsv ${indels_tsv.inspect()} --indels-out "orf_indels.multiqc.tsv" \\
      --summary-tsv ${summary_tsv.inspect()} --summary-out "orf_variants_summary.multiqc.tsv" \\
      --c1-summary-tsv ${c1_summary_tsv.inspect()} --c1-summary-out "samples_vs_c1_variants_summary.multiqc.tsv" \\
      --unshared-tsv ${unshared_tsv.inspect()} --unshared-out "unshared_c1_variants_summary.multiqc.tsv" \\
      --shared-tsv ${shared_tsv.inspect()} --shared-out "shared_across_all_samples.multiqc.tsv" \\
      --shared-summary-tsv ${shared_summary_tsv.inspect()} --shared-summary-out "shared_across_all_samples_summary.multiqc.tsv" \\
      --c1-per-reference-tsv ${c1_per_reference_tsv.inspect()} --c1-per-reference-out "shared_vs_c1_per_reference.multiqc.tsv" \\
      --vs-c1-matrix-out "shared_vs_c1_matrix.multiqc.tsv" \\
      --shared-aa-tsv ${shared_aa_tsv.inspect()} --shared-aa-out "shared_missense_aa_matrix.multiqc.tsv" \\
      ${vs_c1_tsvs.collect { f -> f.toString().inspect() }.join(' ')}
    """
}
