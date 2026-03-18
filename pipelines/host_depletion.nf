/*
 * Run the standalone host-depletion pipeline.
 *
 * Method:
 * - validates trimmed input reads from the input-QC outputs
 * - builds BWA indexes for rat and human references
 * - removes rat reads first and human reads second
 * - renders one host-depletion MultiQC report
 *
 * Usage:
 *   Run this file when host depletion is needed without invoking downstream
 *   analyses.
 *
 */
nextflow.enable.dsl = 2

include { RUN_HOST_DEPLETION } from './workflows/host_depletion_workflow'

workflow {
    RUN_HOST_DEPLETION()
}
