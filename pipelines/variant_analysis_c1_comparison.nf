/*
 * Compare sample ORF variants against known HEV-C1 reference diversity.
 *
 * Method:
 * - resolves the sample-side aggregated variants table from the run
 *   directory (produced by variant_analysis.nf)
 * - calls the same ORF-level substitutions/indels for every HEV-C1 genome in
 *   the tree reference panel (reusing CALL_ORF_VARIANTS/AGGREGATE_ORF_VARIANTS
 *   unchanged), then compares the sample calls against that background set
 *
 * Usage:
 *   Run this file as the standalone entrypoint, after variant_analysis.nf
 *   has already been run in this run directory.
 *
 */
nextflow.enable.dsl = 2

include { RUN_VARIANT_ANALYSIS_C1_COMPARISON } from './workflows/variant_analysis_workflow'

workflow {
    RUN_VARIANT_ANALYSIS_C1_COMPARISON()
}
