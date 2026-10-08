/*
 * Compute pairwise nucleotide identity among the HEV-C1 genomes of the phylogeny.
 *
 * Method:
 * - reuses the alignment and tree published by phylogenetic-analysis
 * - keeps the samples and the HEV-C1 references, computes real-base pairwise
 *   identity and a copy ranked against the tree
 *
 * Usage:
 *   Run this file as the standalone entrypoint for pairwise identity, after
 *   phylogenetic-analysis has been run.
 *
 */
nextflow.enable.dsl = 2

include { RUN_PAIRWISE_IDENTITY } from './workflows/pairwise_identity_workflow'

workflow {
    RUN_PAIRWISE_IDENTITY()
}
