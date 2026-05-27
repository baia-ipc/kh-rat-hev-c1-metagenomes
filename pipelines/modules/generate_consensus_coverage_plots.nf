/*
 * Generate coverage plots from consensus BAM files.
 *
 * Method:
 * - takes BAM files from consensus read mapping (4c_read_quantification)
 * - generates coverage TSV using samtools coverage
 * - creates matplotlib SVG plots showing depth across consensus sequence
 * - includes coverage statistics (mean, max, coverage%) in plot annotations
 *
 * Usage:
 *   Import `GENERATE_CONSENSUS_COVERAGE_PLOTS` after consensus mapping (4c)
 *   to visualize coverage depth for each consensus sequence.
 *
 */
process GENERATE_CONSENSUS_COVERAGE_PLOTS {
    label 'taxonomy_assembly_light'
    conda "${projectDir}/../pipelines/conda_env/consensus_coverage_plots.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_coverage_plot_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_bam), path(consensus_bai), path(consensus_fasta)

    output:
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.coverage.svg"), emit: coverage_plot
    tuple val(sample_id), val(assembler), path("${sample_id}.${assembler}.coverage_summary.json"), emit: coverage_summary

    script:
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/generate_consensus_coverage_plots.py \\
        ${consensus_bam.inspect()} \\
        ${consensus_fasta.inspect()} \\
        --output "${sample_id}.${assembler}.coverage.svg" \\
        --summary-json "${sample_id}.${assembler}.coverage_summary.json"
    """
}
