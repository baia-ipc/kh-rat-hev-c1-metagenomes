/*
 * Annotate per-sample consensus sequences with Prokka.
 *
 * Method:
 * - reads the selected-candidates table emitted by the taxonomy-assembly step
 * - fetches the HEV-C1 reference annotation (NC_038504.1) from NCBI EUtils
 * - runs Prokka on each consensus using HEV-C1 proteins as the trusted source
 * - emits a per-feature presence matrix and a MultiQC report
 *
 * Usage:
 *   Run this file as the standalone entrypoint for the annotation workflow.
 *
 */
nextflow.enable.dsl = 2

include { RUN_ANNOTATION } from './workflows/annotation_workflow'

workflow {
    RUN_ANNOTATION()
}
