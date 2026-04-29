/*
 * Compatibility entrypoint for the reads-first taxonomy selection and assembly pipeline.
 *
 * Method:
 * - delegates to the explicit reads-taxonomy-selection-and-assembly workflow
 * - preserves the historical `taxonomy_assembly` command while the taxonomy
 *   stage is split into explicit alternatives
 *
 * Usage:
 *   Run this file only when compatibility with the previous entrypoint name is
 *   required. Prefer `reads_taxonomy_selection_and_assembly.nf` otherwise.
 *
 */
nextflow.enable.dsl = 2

include { RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY } from './workflows/reads_taxonomy_selection_and_assembly_workflow'

workflow {
    RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY()
}
