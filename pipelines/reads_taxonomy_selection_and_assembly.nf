/*
 * Run the standalone reads-first taxonomy selection and assembly pipeline.
 *
 * Method:
 * - validates host-depleted and trimmed reads from the workspace
 * - classifies reads before assembly, compares assemblers, remaps trimmed
 *   reads, and emits consensus outputs
 * - renders one reads-first taxonomy-selection MultiQC report
 *
 * Usage:
 *   Run this file when HEV recovery should proceed from taxonomically selected
 *   reads rather than from all host-depleted reads.
 *
 */
nextflow.enable.dsl = 2

include { RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY } from './workflows/reads_taxonomy_selection_and_assembly_workflow'

workflow {
    RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY()
}
