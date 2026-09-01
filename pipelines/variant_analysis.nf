/*
 * Call ORF-level substitutions and indels for every sample against the
 * HEV-C1 reference, from already-published polishing-and-annotation outputs.
 *
 * Method:
 * - resolves the candidates table from the run directory, preferring the
 *   frame-restored `corrected_selected_candidates.tsv` emitted by
 *   polishing-and-annotation, matching phylogenetic_analysis.nf's convention
 * - calls variants per sample, then aggregates and summarizes across the cohort
 *
 * Usage:
 *   Run this file as the standalone entrypoint for the variant-analysis
 *   workflow, after polishing-and-annotation has already been run.
 *
 */
nextflow.enable.dsl = 2

include { RUN_VARIANT_ANALYSIS } from './workflows/variant_analysis_workflow'

workflow {
    RUN_VARIANT_ANALYSIS()
}
