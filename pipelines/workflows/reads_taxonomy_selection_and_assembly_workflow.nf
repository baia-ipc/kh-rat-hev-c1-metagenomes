/*
 * Recover HEV candidates by selecting viral reads before assembly.
 *
 * Method:
 * - validates host-depleted and trimmed input pairs
 * - classifies host-depleted reads, extracts viral-enriched read pairs, and
 *   assembles the retained reads with both enabled assemblers
 * - identifies HEV-supported contigs, remaps trimmed reads, and renders one
 *   reads-first taxonomy-selection MultiQC report
 *
 * Usage:
 *   Import `RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY` for standalone
 *   execution or `READS_TAXONOMY_SELECTION_AND_ASSEMBLY_CORE` when
 *   host-depleted and trimmed reads are already available from upstream
 *   workflows.
 *
 */
nextflow.enable.dsl = 2

include { VALIDATE_TAXONOMY_ASSEMBLY_INPUTS } from '../modules/validate_taxonomy_assembly_inputs'
include { RUN_KRAKEN2_EXTRACT } from '../modules/run_kraken2_extract'
include { RUN_CENTRIFUGE_EXTRACT } from '../modules/run_centrifuge_extract'
include { RUN_MEGAHIT } from '../modules/run_megahit'
include { RUN_METASPADES } from '../modules/run_metaspades'
include { IDENTIFY_HEV_DRAFT_REFERENCE } from '../modules/identify_hev_draft_reference'
include { REMAP_CONSENSUS_COVERAGE } from '../modules/remap_consensus_coverage'
include { COMPARE_TAXONOMY_CANDIDATES } from '../modules/compare_taxonomy_candidates'
include { EMIT_SELECTED_TAXONOMY_RESULTS } from '../modules/emit_selected_taxonomy_results'
include { PREPARE_TAXONOMY_ASSEMBLY_MULTIQC_INPUTS } from '../modules/prepare_taxonomy_assembly_multiqc_inputs'
include { RUN_TAXONOMY_ASSEMBLY_MULTIQC_REPORT } from '../modules/run_taxonomy_assembly_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

def validateReadsTaxonomySelectionAndAssemblyParams() {
    def classifier = params.taxonomy_assembly_classifier.toString().trim()
    if (classifier == 'none') {
        error(
            "taxonomy_assembly_classifier = 'none' is not supported by the reads-first " +
            "(4a) workflow: this stage selects reads by classifier taxon, so it needs a " +
            "real classifier. Set taxonomy_assembly_classifier to 'kraken2' or 'centrifuge' " +
            "(and point the matching *_db parameter at a database). Note that 'none' is only " +
            "valid for the assembly-first (4b) workflow used by the main pipeline."
        )
    }
    if (!(classifier in ['kraken2', 'centrifuge'])) {
        error("Unsupported taxonomy_assembly_classifier `${classifier}`. Use 'kraken2' or 'centrifuge'.")
    }

    if (!params.taxonomy_assembly_run_megahit && !params.taxonomy_assembly_run_metaspades) {
        error('At least one assembler must be enabled for reads taxonomy selection and assembly.')
    }

    def hevPanel = new File(
        runtimeRelativePath(params.taxonomy_assembly_hev_reference_panel.toString())
    )
    if (!hevPanel.exists() || !hevPanel.isFile()) {
        error(
            "HEV reference panel `${params.taxonomy_assembly_hev_reference_panel}` " +
            'was not found under the run-visible paths.'
        )
    }

    if (classifier == 'kraken2') {
        def krakenDb = params.taxonomy_assembly_kraken_db.toString().trim()
        if (!krakenDb) {
            error(
                'taxonomy_assembly_kraken_db must be set when classifier ' +
                '`kraken2` is selected.'
            )
        }
        def dbDir = new File(krakenDb)
        if (!dbDir.exists()) {
            error("Kraken2 database `${krakenDb}` was not found.")
        }
    }

    if (classifier == 'centrifuge') {
        def centrifugeDb = params.taxonomy_assembly_centrifuge_db.toString().trim()
        if (!centrifugeDb) {
            error(
                'taxonomy_assembly_centrifuge_db must be set when classifier ' +
                '`centrifuge` is selected.'
            )
        }
        def dbPath = new File(centrifugeDb)
        def prefixOk = dbPath.exists() || new File("${centrifugeDb}.1.cf").exists()
        if (!prefixOk) {
            error("Centrifuge database `${centrifugeDb}` was not found.")
        }
    }
}

def mixChannels(List channels) {
    if (!channels) {
        error('No channels were provided to mixChannels.')
    }
    def mixed = channels.first()
    channels.tail().each { channel ->
        mixed = mixed.mix(channel)
    }
    mixed
}

workflow READS_TAXONOMY_SELECTION_AND_ASSEMBLY_CORE {
    take:
    human_depleted_reads
    trimmed_reads

    main:
    validateReadsTaxonomySelectionAndAssemblyParams()

    methodsFile = file(codeRelativePath(params.taxonomy_assembly_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.taxonomy_assembly_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.taxonomy_assembly_multiqc_config.toString()))
    referenceManifestFile = file(runtimeRelativePath(params.reference_manifest.toString()))
    hevPanelFile = file(runtimeRelativePath(params.taxonomy_assembly_hev_reference_panel.toString()))

    if (!methodsFile.exists()) {
        error("Reads-taxonomy methods file `${params.taxonomy_assembly_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Reads-taxonomy workflow diagram `${params.taxonomy_assembly_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Reads-taxonomy MultiQC config `${params.taxonomy_assembly_multiqc_config}` was not found.")
    }
    if (!referenceManifestFile.exists()) {
        error("Reference manifest `${params.reference_manifest}` was not found.")
    }
    if (!hevPanelFile.exists()) {
        error("HEV panel `${params.taxonomy_assembly_hev_reference_panel}` was not found.")
    }

    classifierInput = human_depleted_reads.map { sample_id, read1, read2 ->
        tuple(sample_id, read1, read2, 'reads_taxonomy_selection')
    }
    classification = params.taxonomy_assembly_classifier.toString().trim() == 'kraken2'
        ? RUN_KRAKEN2_EXTRACT(classifierInput)
        : RUN_CENTRIFUGE_EXTRACT(classifierInput)
    assemblyInputReads = classification.extracted_reads

    assemblyOutputs = []
    if (params.taxonomy_assembly_run_megahit) {
        assemblyOutputs << RUN_MEGAHIT(assemblyInputReads).assembly
    }
    if (params.taxonomy_assembly_run_metaspades) {
        assemblyOutputs << RUN_METASPADES(assemblyInputReads).assembly
    }
    combinedAssemblies = mixChannels(assemblyOutputs)

    identifiedDrafts = IDENTIFY_HEV_DRAFT_REFERENCE(
        combinedAssemblies,
        Channel.value(hevPanelFile),
    )

    remapInputs = identifiedDrafts.draft_reference
        .combine(trimmed_reads, by: 0)
        .map {
            sample_id,
            assembler,
            draft_fasta,
            draft_summary_tsv,
            draft_summary_json,
            trimmed_read1,
            trimmed_read2 ->
                tuple(
                    sample_id,
                    assembler,
                    draft_fasta,
                    draft_summary_tsv,
                    draft_summary_json,
                    trimmed_read1,
                    trimmed_read2,
                )
        }

    remapSummaries = REMAP_CONSENSUS_COVERAGE(remapInputs)
    selectedCandidates = COMPARE_TAXONOMY_CANDIDATES(
        remapSummaries.remap_summary
            .map { sample_id, assembler, summary_tsv, summary_json -> summary_tsv }
            .collect()
    )

    selectedResults = EMIT_SELECTED_TAXONOMY_RESULTS(selectedCandidates.selected_candidates)

    multiqcInputs = PREPARE_TAXONOMY_ASSEMBLY_MULTIQC_INPUTS(
        methodsFile,
        diagramFile,
        referenceManifestFile,
        classification.summary_tsv
            .map { sample_id, summary_tsv -> summary_tsv }
            .collect(),
        combinedAssemblies
            .map { sample_id, assembler, assembly_fasta, summary_tsv, summary_json -> summary_tsv }
            .collect(),
        identifiedDrafts.draft_reference
            .map { sample_id, assembler, draft_fasta, draft_summary_tsv, draft_summary_json -> draft_summary_tsv }
            .collect(),
        remapSummaries.remap_summary
            .map { sample_id, assembler, summary_tsv, summary_json -> summary_tsv }
            .collect(),
        selectedCandidates.selected_candidates,
    )

    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.locations_tsv,
            multiqcInputs.extraction_summary_tsv,
            multiqcInputs.readset_summary_tsv,
            multiqcInputs.taxonomy_summary_tsv,
            multiqcInputs.assembly_comparison_tsv,
            multiqcInputs.megahit_assembly_comparison_tsv,
            multiqcInputs.metaspades_assembly_comparison_tsv,
            multiqcInputs.coverage_summary_tsv,
            multiqcInputs.megahit_coverage_summary_tsv,
            multiqcInputs.metaspades_coverage_summary_tsv,
            multiqcInputs.selection_summary_tsv,
            multiqcInputs.megahit_results_tsv,
            multiqcInputs.metaspades_results_tsv,
            multiqcInputs.software_versions_tsv,
        )
        .collect()

    multiqcReport = RUN_TAXONOMY_ASSEMBLY_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
    )

    emit:
    classifier_summary = classification.summary_tsv
    selected_candidates = selectedCandidates.selected_candidates
    final_status = selectedCandidates.final_status
    selected_results = selectedResults.selected_results
    multiqc_report = multiqcReport.report_html
}

workflow RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY {
    main:
    validateReadsTaxonomySelectionAndAssemblyParams()

    manifestFile = file(runtimeRelativePath(params.taxonomy_assembly_manifest.toString()))
    if (!manifestFile.exists()) {
        error("Reads-taxonomy manifest `${params.taxonomy_assembly_manifest}` was not found.")
    }

    validatedStep = VALIDATE_TAXONOMY_ASSEMBLY_INPUTS(manifestFile)
    validatedManifest = validatedStep.validated_manifest

    humanDepletedReads = validatedManifest
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple(
                row.sample_id?.trim(),
                file(runtimeRelativePath(row.clean_read1?.trim())),
                file(runtimeRelativePath(row.clean_read2?.trim())),
            )
        }

    trimmedReads = validatedManifest
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple(
                row.sample_id?.trim(),
                file(runtimeRelativePath(row.trimmed_read1?.trim())),
                file(runtimeRelativePath(row.trimmed_read2?.trim())),
            )
        }

    core = READS_TAXONOMY_SELECTION_AND_ASSEMBLY_CORE(humanDepletedReads, trimmedReads)

    emit:
    validated_manifest = validatedManifest
    classifier_summary = core.classifier_summary
    selected_candidates = core.selected_candidates
    final_status = core.final_status
    selected_results = core.selected_results
    multiqc_report = core.multiqc_report
}
