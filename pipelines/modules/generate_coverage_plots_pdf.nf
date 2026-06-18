/*
 * Combine per-isolate coverage plots into a single A4 PDF.
 *
 * Method:
 * - takes the per-position depth TSVs for all isolates (bwa mem of reads to the
 *   HEV-C1 reference, in shared reference coordinates)
 * - lays the scaled-down coverage plots out in a two-column, seven-row grid
 *   that fits an A4 page
 *
 * Usage:
 *   Import `GENERATE_COVERAGE_PLOTS_PDF` after remapping to produce a single
 *   overview PDF of all isolate coverage plots.
 *
 */
process GENERATE_COVERAGE_PLOTS_PDF {
    label 'taxonomy_assembly_light'
    conda "${projectDir}/../pipelines/conda_env/reference_coverage_plots.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_coverage_plot_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_ids), path(depth_tsvs)

    output:
    path("coverage_plots.pdf"), emit: coverage_pdf

    script:
    def entries = [sample_ids, depth_tsvs]
        .transpose()
        .collect { sid, depth -> "${sid}=${depth.getName()}".inspect() }
        .join(' ')
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/generate_coverage_plots_pdf.py \\
        ${entries} \\
        --from-depth \\
        --output coverage_plots.pdf \\
        --columns 2 \\
        --rows 7
    """
}
