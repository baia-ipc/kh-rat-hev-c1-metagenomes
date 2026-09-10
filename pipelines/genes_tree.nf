/*
 * Build a phylogeny per gene (ORF1/ORF2/ORF3) from already-published outputs.
 *
 * Method:
 * - reuses the combined sequence set the whole-genome tree was built from, and
 *   the curated gene coordinates from polishing-and-annotation
 * - fetches the tree references' own GenBank annotation for their coordinates
 * - aligns, trims and infers one tree per gene
 *
 * Usage:
 *   Run this file as the standalone entrypoint for the per-gene phylogeny,
 *   after polishing-and-annotation and phylogenetic-analysis have been run.
 *
 */
nextflow.enable.dsl = 2

include { RUN_GENES_TREE } from './workflows/genes_tree_workflow'

workflow {
    RUN_GENES_TREE()
}
