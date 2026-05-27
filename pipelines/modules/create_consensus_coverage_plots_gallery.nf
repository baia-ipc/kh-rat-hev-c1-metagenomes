/*
 * Create an HTML gallery of consensus coverage plots for the MultiQC report.
 *
 * Method:
 * - collects all consensus coverage plot SVG and summary JSON files
 * - generates a single HTML page with all plots and statistics
 * - ready for embedding in MultiQC report
 *
 * Usage:
 *   Import `CREATE_CONSENSUS_COVERAGE_PLOTS_GALLERY` after consensus coverage plots
 *   have been generated.
 *
 */
process CREATE_CONSENSUS_COVERAGE_PLOTS_GALLERY {
    label 'taxonomy_assembly_light'
    conda "${projectDir}/../pipelines/conda_env/consensus_coverage_plots.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_coverage_plot_dir}", mode: 'copy', overwrite: true

    input:
    path(coverage_plots_dir)

    output:
    path("consensus_coverage_plots_gallery.html"), emit: gallery_html

    script:
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/create_coverage_plots_gallery.py \\
        ${coverage_plots_dir} \\
        --output consensus_coverage_plots_gallery.html
    """
}
