/*
 * Run the standalone input quality-control and preprocessing pipeline.
 *
 * Method:
 * - validates paired FASTQ inputs from the sample manifest
 * - runs FastQC before filtering
 * - trims and filters reads with fastp
 * - reruns FastQC on filtered reads and renders one MultiQC report
 *
 * Usage:
 *   Run this file when input validation, trimming, and input-level reporting
 *   are needed without invoking downstream analyses.
 *
 */
nextflow.enable.dsl = 2

include { RUN_INPUT_QC } from './workflows/input_qc_workflow'

workflow {
    RUN_INPUT_QC()
}
