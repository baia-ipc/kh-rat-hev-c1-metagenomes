/*
 * Polish and annotate per-sample consensus sequences.
 *
 * Method:
 * - reads the selected-candidates table emitted by the taxonomy-assembly step
 * - fetches the HEV-C1 reference annotation (NC_038504.1) from NCBI EUtils
 * - restores CDS reading frames (MACSE), annotates with Prokka/Liftoff/tBLASTn,
 *   curates features, and emits NCBI feature tables
 * - emits a per-feature presence matrix and a MultiQC report
 *
 * Usage:
 *   Run this file as the standalone entrypoint for the polishing-and-annotation
 *   workflow.
 *
 */
nextflow.enable.dsl = 2

include { RUN_POLISHING_AND_ANNOTATION } from './workflows/polishing_and_annotation_workflow'

workflow {
    RUN_POLISHING_AND_ANNOTATION()
}
