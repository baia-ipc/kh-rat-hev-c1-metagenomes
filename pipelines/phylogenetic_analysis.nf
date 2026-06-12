/*
 * Build the phylogenetic tree from per-sample consensus and reference sequences.
 *
 * Method:
 * - resolves the candidates table from the run directory, preferring the
 *   frame-restored `corrected_selected_candidates.tsv` emitted by
 *   polishing-and-annotation so the tree is built on the final sequences
 * - filters consensus by quality, aligns with the tree reference panel,
 *   trims, and infers a maximum-likelihood tree
 *
 * Usage:
 *   Run this file as the standalone entrypoint for the phylogenetics workflow.
 *
 */
nextflow.enable.dsl = 2

include { RUN_PHYLOGENETIC_ANALYSIS } from './workflows/phylogenetic_analysis_workflow'

workflow {
    RUN_PHYLOGENETIC_ANALYSIS()
}
