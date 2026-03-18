/*
 * Validate raw inputs, preprocess them, and render the input-QC report.
 *
 * Method:
 * - validates the sample manifest and mate-pair readability
 * - runs FastQC on raw and filtered reads
 * - trims reads with fastp
 * - prepares helper tables and renders the input-QC MultiQC report
 *
 * Usage:
 *   Import `RUN_INPUT_QC` into entrypoints or other workflows that need the
 *   input quality-control and preprocessing logic.
 *
 */
nextflow.enable.dsl = 2

include { VALIDATE_INPUT_QC_MANIFEST } from '../modules/validate_input_qc_manifest'
include { FASTQC_READS as FASTQC_RAW_READS } from '../modules/fastqc'
include { FASTQC_READS as FASTQC_FILTERED_READS } from '../modules/fastqc'
include { FASTP_FILTER_READS } from '../modules/fastp'
include { PREPARE_INPUT_QC_MULTIQC_INPUTS } from '../modules/prepare_input_qc_multiqc_inputs'
include { RUN_INPUT_QC_MULTIQC_REPORT } from '../modules/run_input_qc_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

workflow RUN_INPUT_QC {
    main:
    manifestFile = file(runtimeRelativePath(params.input_qc_manifest.toString()))
    methodsFile = file(codeRelativePath(params.input_qc_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.input_qc_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.input_qc_multiqc_config.toString()))

    if (!manifestFile.exists()) {
        error("Input-QC manifest `${params.input_qc_manifest}` was not found.")
    }
    if (!methodsFile.exists()) {
        error("Input-QC methods file `${params.input_qc_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Input-QC workflow diagram `${params.input_qc_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Input-QC MultiQC config `${params.input_qc_multiqc_config}` was not found.")
    }

    manifestStep = VALIDATE_INPUT_QC_MANIFEST(manifestFile)
    validatedManifest = manifestStep.validated_manifest

    samples = validatedManifest
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple(
                row.sample_id?.trim(),
                file(runtimeRelativePath(row.input_read1?.trim())),
                file(runtimeRelativePath(row.input_read2?.trim()))
            )
        }

    rawFastqc = FASTQC_RAW_READS(samples.map { sample_id, read1, read2 ->
        tuple(sample_id, read1, read2, 'raw')
    })

    trimmed = FASTP_FILTER_READS(samples)

    filteredFastqc = FASTQC_FILTERED_READS(trimmed.trimmed_reads.map { sample_id, read1, read2 ->
        tuple(sample_id, read1, read2, 'filtered')
    })

    multiqcInputs = PREPARE_INPUT_QC_MULTIQC_INPUTS(methodsFile, diagramFile, trimmed.fastp_json.collect())
    stagedMultiqcInputs = rawFastqc.fastqc_zip
        .mix(filteredFastqc.fastqc_zip)
        .mix(trimmed.fastp_json)
        .mix(multiqcInputs.methods_html)
        .mix(multiqcInputs.diagram_html)
        .mix(multiqcInputs.locations_tsv)
        .mix(multiqcInputs.filtering_summary_tsv)
        .mix(multiqcInputs.software_versions_tsv)
        .collect()

    multiqcReport = RUN_INPUT_QC_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs
    )

    emit:
    validated_manifest = validatedManifest
    trimmed_reads = trimmed.trimmed_reads
    fastp_json = trimmed.fastp_json
    multiqc_report = multiqcReport.report_html
}
