/*
 * Run the standalone reference-preparation pipeline.
 *
 * Method:
 * - exposes `PREP_REFDATA` as an independently runnable analysis
 * - preserves the same refdata and outs contract used by the main pipeline
 *
 * Usage:
 *   Run this file when reference preparation is needed without invoking the
 *   full pipeline.
 *
 */
nextflow.enable.dsl = 2

include { PREP_REFDATA } from './workflows/refdata_prep_workflow'

workflow {
    PREP_REFDATA()
}
