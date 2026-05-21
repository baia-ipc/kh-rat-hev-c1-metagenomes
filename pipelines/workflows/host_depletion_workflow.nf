/*
 * Remove rat and human reads from trimmed paired-end libraries.
 *
 * Method:
 * - validates the trimmed-read inputs expected from input-QC
 * - builds BWA indexes from the rat and human reference assets
 * - filters non-host read pairs after rat and human mapping
 * - prepares the host-depletion MultiQC report inputs
 *
 * Usage:
 *   Import `RUN_HOST_DEPLETION` for standalone execution or
 *   `HOST_DEPLETION_CORE` when trimmed reads are already available from an
 *   upstream workflow.
 *
 */
nextflow.enable.dsl = 2

include { VALIDATE_HOST_DEPLETION_INPUTS } from '../modules/validate_host_depletion_inputs'
include { BUILD_BWA_INDEX as BUILD_RAT_BWA_INDEX } from '../modules/build_bwa_index'
include { BUILD_BWA_INDEX as BUILD_HUMAN_BWA_INDEX } from '../modules/build_bwa_index'
include { FILTER_HOST_READS as FILTER_RAT_READS } from '../modules/filter_host_reads'
include { FILTER_HOST_READS as FILTER_HUMAN_READS } from '../modules/filter_host_reads'
include { PREPARE_HOST_DEPLETION_MULTIQC_INPUTS } from '../modules/prepare_host_depletion_multiqc_inputs'
include { RUN_HOST_DEPLETION_MULTIQC_REPORT } from '../modules/run_host_depletion_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

def readReferenceManifestRows() {
    def manifestFile = new File(runtimeRelativePath(params.reference_manifest.toString()))
    if (!manifestFile.exists()) {
        error("Reference manifest `${params.reference_manifest}` was not found.")
    }

    def lines = manifestFile.readLines().findAll { it.trim() }
    if (lines.size() < 2) {
        error("Reference manifest `${params.reference_manifest}` is empty.")
    }

    def header = lines.first().split('\t', -1)
    lines.tail().collect { line ->
        def values = line.split('\t', -1)
        def row = [:]
        header.eachWithIndex { column, idx -> row[column] = idx < values.size() ? values[idx].trim() : '' }
        row
    }
}

def referenceRow(String referenceId) {
    def row = readReferenceManifestRows().find { it.reference_id == referenceId }
    if (!row) {
        error("Reference `${referenceId}` was not found in `${params.reference_manifest}`.")
    }
    row
}

def resolveReferenceFile(Map row) {
    def referenceDir = new File(runtimeRelativePath("${params.refdata_dir}/${row.reference_id}"))
    if (!referenceDir.exists() || !referenceDir.isDirectory()) {
        error("Reference directory `${params.refdata_dir}/${row.reference_id}` was not found.")
    }
    def files = (referenceDir.listFiles() ?: []) as List
    def referenceFiles = files.findAll { it.isFile() && !it.name.startsWith('.') }
    if (referenceFiles.size() != 1) {
        error(
            "Reference `${row.reference_id}` must resolve to exactly one file under `${params.refdata_dir}/${row.reference_id}`, " +
            "but found ${referenceFiles.size()}."
        )
    }
    file(referenceFiles.first().canonicalPath)
}

def hostReferenceChannel(String referenceId) {
    def row = referenceRow(referenceId)
    Channel.of(tuple(row, resolveReferenceFile(row)))
}

def resolvePublishedIndexBundle(String referenceId) {
    def indexDir = new File(
        runtimeRelativePath("${params.host_depletion_index_dir}/${referenceId}")
    )
    if (!indexDir.exists() || !indexDir.isDirectory()) {
        return null
    }

    def expectedFiles = [
        "${referenceId}.fa",
        "${referenceId}.fa.amb",
        "${referenceId}.fa.ann",
        "${referenceId}.fa.bwt",
        "${referenceId}.fa.pac",
        "${referenceId}.fa.sa",
    ]

    def missingFiles = expectedFiles.findAll { name ->
        !new File(indexDir, name).isFile()
    }
    if (missingFiles) {
        return null
    }

    expectedFiles.collect { name ->
        file(new File(indexDir, name).canonicalPath)
    }
}

workflow HOST_DEPLETION_CORE {
    take:
    trimmed_reads
    fastp_json_reports

    main:
    methodsFile = file(codeRelativePath(params.host_depletion_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.host_depletion_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.host_depletion_multiqc_config.toString()))
    referenceManifestFile = file(runtimeRelativePath(params.reference_manifest.toString()))

    if (!methodsFile.exists()) {
        error("Host-depletion methods file `${params.host_depletion_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Host-depletion workflow diagram `${params.host_depletion_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Host-depletion MultiQC config `${params.host_depletion_multiqc_config}` was not found.")
    }
    if (!referenceManifestFile.exists()) {
        error("Reference manifest `${params.reference_manifest}` was not found.")
    }

    ratReferenceId = params.host_depletion_rat_reference_id.toString()
    ratReferenceRow = referenceRow(ratReferenceId)
    ratPublishedIndex = resolvePublishedIndexBundle(ratReferenceId)
    ratReferenceIndex = ratPublishedIndex
        ? Channel.of(tuple(ratReferenceRow, ratPublishedIndex))
        : BUILD_RAT_BWA_INDEX(
            Channel.of(tuple(ratReferenceRow, resolveReferenceFile(ratReferenceRow)))
        ).indexed_reference
    if (ratPublishedIndex) {
        log.info(
            "Reusing published BWA index for `${ratReferenceId}` from " +
            "`${params.host_depletion_index_dir}/${ratReferenceId}`."
        )
    }

    humanReferenceId = params.host_depletion_human_reference_id.toString()
    humanReferenceRow = referenceRow(humanReferenceId)
    humanPublishedIndex = resolvePublishedIndexBundle(humanReferenceId)
    humanReferenceIndex = humanPublishedIndex
        ? Channel.of(tuple(humanReferenceRow, humanPublishedIndex))
        : BUILD_HUMAN_BWA_INDEX(
            Channel.of(
                tuple(humanReferenceRow, resolveReferenceFile(humanReferenceRow))
            )
        ).indexed_reference
    if (humanPublishedIndex) {
        log.info(
            "Reusing published BWA index for `${humanReferenceId}` from " +
            "`${params.host_depletion_index_dir}/${humanReferenceId}`."
        )
    }

    ratStageInputs = trimmed_reads
        .combine(ratReferenceIndex)
        .map { sample_id, read1, read2, reference_meta, reference_bundle ->
            tuple(sample_id, read1, read2, 'rat', reference_meta, reference_bundle)
        }

    ratFiltered = FILTER_RAT_READS(ratStageInputs)

    humanStageInputs = ratFiltered.nonhost_reads
        .combine(humanReferenceIndex)
        .map { sample_id, read1, read2, reference_meta, reference_bundle ->
            tuple(sample_id, read1, read2, 'human', reference_meta, reference_bundle)
        }

    humanFiltered = FILTER_HUMAN_READS(humanStageInputs)

    multiqcInputs = PREPARE_HOST_DEPLETION_MULTIQC_INPUTS(
        methodsFile,
        diagramFile,
        referenceManifestFile,
        fastp_json_reports.collect(),
        ratFiltered.counts_json.collect(),
        humanFiltered.counts_json.collect(),
    )

    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.locations_tsv,
            multiqcInputs.accounting_tsv,
            multiqcInputs.nucleotide_accounting_tsv,
            multiqcInputs.software_versions_tsv,
        )
        .collect()

    multiqcReport = RUN_HOST_DEPLETION_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs
    )

    emit:
    rat_depleted_reads = ratFiltered.nonhost_reads
    human_depleted_reads = humanFiltered.nonhost_reads
    read_accounting = multiqcInputs.accounting_tsv
    multiqc_report = multiqcReport.report_html
}

workflow RUN_HOST_DEPLETION {
    main:
    manifestFile = file(runtimeRelativePath(params.host_depletion_manifest.toString()))

    if (!manifestFile.exists()) {
        error("Host-depletion manifest `${params.host_depletion_manifest}` was not found.")
    }

    validatedStep = VALIDATE_HOST_DEPLETION_INPUTS(manifestFile)
    validatedManifest = validatedStep.validated_manifest

    trimmedReads = validatedManifest
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple(
                row.sample_id?.trim(),
                file(runtimeRelativePath(row.trimmed_read1?.trim())),
                file(runtimeRelativePath(row.trimmed_read2?.trim())),
            )
        }

    fastpJsonReports = validatedManifest
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            file(runtimeRelativePath(row.fastp_json?.trim()))
        }

    core = HOST_DEPLETION_CORE(trimmedReads, fastpJsonReports)

    emit:
    validated_manifest = validatedManifest
    rat_depleted_reads = core.rat_depleted_reads
    human_depleted_reads = core.human_depleted_reads
    read_accounting = core.read_accounting
    multiqc_report = core.multiqc_report
}
