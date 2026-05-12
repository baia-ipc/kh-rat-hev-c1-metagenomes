/*
 * Run the standalone tree-reference-preparation pipeline.
 *
 * Method:
 * - exposes `PREP_TREE_REFDATA` as an independently runnable analysis
 * - prepares reference sequences for phylogenetic tree construction
 *
 * Usage:
 *   Run this file when tree reference preparation is needed without invoking the
 *   full pipeline.
 *
 */
nextflow.enable.dsl = 2

include { PREP_TREE_REFDATA } from './workflows/tree_refdata_prep_workflow'

workflow {
    PREP_TREE_REFDATA()
}
