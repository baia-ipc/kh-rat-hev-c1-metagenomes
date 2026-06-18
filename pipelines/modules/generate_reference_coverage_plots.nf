/*
 * Generate per-isolate coverage plots from the bwa mem reads->reference depth.
 *
 * Method:
 * - takes the per-position depth TSV of reads mapped to the HEV-C1 reference
 *   with bwa mem (reference coordinates, shared across isolates)
 * - creates matplotlib SVG plots showing depth across the reference sequence
 * - titles each plot with the isolate name only
 *
 * Usage:
 *   Import `GENERATE_REFERENCE_COVERAGE_PLOTS` after reference mapping to
 *   visualize coverage depth across the HEV-C1 reference for each isolate.
 *
 */
process GENERATE_REFERENCE_COVERAGE_PLOTS {
    label 'taxonomy_assembly_light'
    conda "${projectDir}/../pipelines/conda_env/reference_coverage_plots.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_coverage_plot_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(depth_tsv)

    output:
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.coverage.svg"), emit: coverage_plot
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.coverage_summary.json"), emit: coverage_summary

    script:
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/generate_reference_coverage_plots.py \\
        --depth-tsv ${depth_tsv} \\
        --output "${sample_id}.${assembler}.coverage.svg" \\
        --summary-json "${sample_id}.${assembler}.coverage_summary.json" \\
        --title "${sample_id}"
    """
}
