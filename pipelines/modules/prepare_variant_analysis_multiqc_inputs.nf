/*
 * Prepare MultiQC input files for the variant-analysis workflow.
 *
 * Method:
 * - wraps the methods paragraph into an HTML section, and inlines the
 *   diagram SVG's markup directly (matching phylogenetic_analysis's own
 *   diagram embedding), plus the conda env into a software-versions table
 * - rewrites the three cohort-wide tables with a synthesized unique "Sample"
 *   key column prepended (MultiQC's table module needs one to tell rows
 *   apart; matching the same convention HPV's own multiqc-prep script uses)
 *
 * Usage:
 *   Import `PREPARE_VARIANT_ANALYSIS_MULTIQC_INPUTS` once per run.
 *
 */
process PREPARE_VARIANT_ANALYSIS_MULTIQC_INPUTS {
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

    output:
    path('variant_analysis.methods_summary.html'), emit: methods_html
    path('variant_analysis.pipeline_diagram.html'), emit: diagram_html
    path('variant_analysis.software_versions.multiqc.tsv'), emit: software_versions_tsv
    path('orf_variants.multiqc.tsv'), emit: variants_mqc_tsv
    path('orf_indels.multiqc.tsv'), emit: indels_mqc_tsv
    path('orf_variants_summary.multiqc.tsv'), emit: summary_mqc_tsv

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
      --summary-tsv ${summary_tsv.inspect()} --summary-out "orf_variants_summary.multiqc.tsv"
    """
}
