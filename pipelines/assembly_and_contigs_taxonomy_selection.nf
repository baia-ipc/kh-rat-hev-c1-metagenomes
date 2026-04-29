/*
 * Run the standalone assembly-first and contig-selection pipeline.
 *
 * Method:
 * - validates host-depleted and trimmed reads from the workspace
 * - assembles all host-depleted reads, selects HEV contigs from the resulting
 *   assemblies, remaps trimmed reads, and emits consensus outputs
 * - renders one contig-selection MultiQC report
 *
 * Usage:
 *   Run this file when HEV recovery should proceed from full host-depleted
 *   read assemblies with contig-level taxonomic selection.
 *
 */
nextflow.enable.dsl = 2

include { RUN_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION } from './workflows/assembly_and_contigs_taxonomy_selection_workflow'

workflow {
    RUN_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION()
}
