/*
 * Recover HEV candidates by assembling all host-depleted reads first and then
 * selecting HEV contigs from the assemblies.
 *
 * Method:
 * - validates host-depleted and trimmed input pairs
 * - assembles the full host-depleted read sets with metaSPAdes
 * - identifies HEV-supported contigs with BLASTn plus host minimap2 screens,
 *   builds sample-specific drafts, remaps trimmed reads, and renders one
 *   contig-selection MultiQC report
 *
 * Usage:
 *   Import `RUN_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION` for standalone
 *   execution or `ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_CORE` when
 *   host-depleted and trimmed reads are already available from upstream
 *   workflows.
 *
 */
nextflow.enable.dsl = 2

include { VALIDATE_TAXONOMY_ASSEMBLY_INPUTS } from '../modules/validate_taxonomy_assembly_inputs'
include { RUN_METASPADES } from '../modules/run_metaspades'
include { BUILD_MINIMAP2_INDEX as BUILD_RAT_MINIMAP2_INDEX } from '../modules/build_minimap2_index'
include { SCREEN_ASSEMBLY_CONTIGS_WITH_MINIMAP2 } from '../modules/screen_assembly_contigs_with_minimap2'
include { REMAP_CONSENSUS_COVERAGE } from '../modules/remap_consensus_coverage'
include { GENERATE_REFERENCE_COVERAGE_PLOTS } from '../modules/generate_reference_coverage_plots'
include { GENERATE_COVERAGE_PLOTS_PDF } from '../modules/generate_coverage_plots_pdf'
include { BUILD_BOWTIE2_CONSENSUS_INDEX } from '../modules/build_bowtie2_consensus_index'
include { BUILD_BOWTIE2_REFERENCE_INDEX } from '../modules/build_bowtie2_reference_index'
include { MAP_DEPLETED_READS_BOWTIE2_CONSENSUS } from '../modules/map_depleted_reads_bowtie2'
include { MAP_DEPLETED_READS_BOWTIE2_REFERENCE } from '../modules/map_depleted_reads_bowtie2'
include { MAP_READS_BWA_REFERENCE_COVERAGE } from '../modules/map_reads_bwa_reference_coverage'
include { COUNT_BOWTIE2_MAPPED_READS } from '../modules/count_bowtie2_mapped_reads'
include { MERGE_READ_COUNTS } from '../modules/count_bowtie2_mapped_reads'
include { COMPARE_TAXONOMY_CANDIDATES } from '../modules/compare_taxonomy_candidates'
include { EMIT_SELECTED_TAXONOMY_RESULTS } from '../modules/emit_selected_taxonomy_results'
include { PREPARE_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_MULTIQC_INPUTS } from '../modules/prepare_assembly_and_contigs_taxonomy_selection_multiqc_inputs'
include { RUN_TAXONOMY_ASSEMBLY_MULTIQC_REPORT } from '../modules/run_taxonomy_assembly_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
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

def validateAssemblyAndContigsParams() {
    if (!params.taxonomy_assembly_run_metaspades) {
        error('metaSPAdes assembler must be enabled for assembly and contigs taxonomy selection.')
    }

    def classifier = params.taxonomy_assembly_classifier.toString().trim()
    if (!['kraken2', 'centrifuge', 'none'].contains(classifier)) {
        error("Unsupported taxonomy_assembly_classifier `${classifier}`. Use 'kraken2', 'centrifuge', or 'none'.")
    }
    // `none` skips the broad residual-taxonomy classifier entirely. The HEV genome
    // is selected from the assembled contigs by BLASTn against the HEV reference
    // panel plus the minimap2 host screen, so no classifier database is required;
    // only the bacteria/archaea/other-viruses residual-taxonomy breakdown is omitted.
    if (classifier == 'kraken2') {
        def krakenDb = params.taxonomy_assembly_kraken_db.toString().trim()
        if (!krakenDb) {
            error(
                'taxonomy_assembly_kraken_db must be set when classifier ' +
                '`kraken2` is selected.'
            )
        }
        if (!new File(krakenDb).exists()) {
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

    def hevPanel = new File(
        runtimeRelativePath(params.taxonomy_assembly_hev_reference_panel.toString())
    )
    if (!hevPanel.exists() || !hevPanel.isFile()) {
        error(
            "HEV reference panel `${params.taxonomy_assembly_hev_reference_panel}` " +
            'was not found under the run-visible paths.'
        )
    }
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

def resolvePublishedMinimap2Index(String referenceId) {
    def indexFile = new File(
        runtimeRelativePath("${params.taxonomy_assembly_derived_dir}/minimap2_indexes/${referenceId}/${referenceId}.mmi")
    )
    if (!indexFile.isFile()) {
        return null
    }
    file(indexFile.canonicalPath)
}

workflow ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_CORE {
    take:
    human_depleted_reads
    trimmed_reads

    main:
    validateAssemblyAndContigsParams()

    methodsFile = file(codeRelativePath(params.taxonomy_assembly_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.taxonomy_assembly_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.taxonomy_assembly_multiqc_config.toString()))
    referenceManifestFile = file(runtimeRelativePath(params.reference_manifest.toString()))
    hevPanelFile = file(runtimeRelativePath(params.taxonomy_assembly_hev_reference_panel.toString()))

    if (!methodsFile.exists()) {
        error("Assembly-and-contigs methods file `${params.taxonomy_assembly_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Assembly-and-contigs workflow diagram `${params.taxonomy_assembly_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Assembly-and-contigs MultiQC config `${params.taxonomy_assembly_multiqc_config}` was not found.")
    }
    if (!referenceManifestFile.exists()) {
        error("Reference manifest `${params.reference_manifest}` was not found.")
    }
    if (!hevPanelFile.exists()) {
        error("HEV panel `${params.taxonomy_assembly_hev_reference_panel}` was not found.")
    }

    metaspadesAssembly = RUN_METASPADES(human_depleted_reads).assembly
    combinedAssemblies = metaspadesAssembly
    ratReferenceId = params.host_depletion_rat_reference_id.toString()
    ratReferenceRow = referenceRow(ratReferenceId)
    ratPublishedIndex = resolvePublishedMinimap2Index(ratReferenceId)
    ratReferenceIndex = ratPublishedIndex
        ? Channel.of(tuple(ratReferenceRow, ratPublishedIndex))
        : BUILD_RAT_MINIMAP2_INDEX(
            Channel.of(tuple(ratReferenceRow, resolveReferenceFile(ratReferenceRow)))
        ).indexed_reference

    screenedAssemblyInputs = combinedAssemblies
        .combine(ratReferenceIndex)
        .map {
            sample_id,
            assembler,
            assembly_fasta,
            assembly_summary_tsv,
            assembly_summary_json,
            rat_meta,
            rat_index ->
                tuple(
                    sample_id,
                    assembler,
                    assembly_fasta,
                    assembly_summary_tsv,
                    assembly_summary_json,
                    rat_meta,
                    rat_index,
                    hevPanelFile,
                )
        }

    screenedAssemblies = SCREEN_ASSEMBLY_CONTIGS_WITH_MINIMAP2(screenedAssemblyInputs)

    remapInputs = screenedAssemblies.draft_reference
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

    // Build bowtie2 indexes for consensus sequences
    consensusIndexInputs = remapSummaries.consensus
    bowtie2ConsensusIndexes = BUILD_BOWTIE2_CONSENSUS_INDEX(consensusIndexInputs)

    // Prepare inputs for consensus mapping
    consensusMappingInputs = bowtie2ConsensusIndexes.indexed_consensus
        .combine(human_depleted_reads, by: 0)
        .map {
            sample_id,
            assembler,
            index_files,
            read1,
            read2 ->
                tuple(
                    sample_id,
                    assembler,
                    read1,
                    read2,
                    index_files,
                )
        }

    consensusMappedBams = MAP_DEPLETED_READS_BOWTIE2_CONSENSUS(consensusMappingInputs)

    // Build bowtie2 index for reference - use the same reference as hevPanelFile
    hevReferenceFile = hevPanelFile
    bowtie2ReferenceIndex = BUILD_BOWTIE2_REFERENCE_INDEX(Channel.of(hevReferenceFile))

    // Prepare inputs for reference mapping - pair each sample with the reference index
    referenceMappingInputs = human_depleted_reads
        .map {
            sample_id,
            read1,
            read2 ->
                tuple(sample_id, read1, read2)
        }
        .combine(bowtie2ReferenceIndex.indexed_reference.toList())
        .map {
            sample_id,
            read1,
            read2,
            index_files_list ->
                def index_files = index_files_list.flatten()
                tuple(sample_id, read1, read2, index_files)
        }

    referenceMappedBams = MAP_DEPLETED_READS_BOWTIE2_REFERENCE(referenceMappingInputs)

    // Map reads to the HEV-C1 reference with bwa mem for coverage plotting.
    // bwa mem (local alignment) retains divergent reads, and the depth is in
    // reference coordinates so all isolates share the same coordinate system.
    bwaReferenceCoverage = MAP_READS_BWA_REFERENCE_COVERAGE(
        trimmed_reads.map { sample_id, read1, read2 ->
            tuple(sample_id, read1, read2, hevReferenceFile)
        }
    )

    // Generate per-isolate coverage plots from the bwa mem reads->reference
    // depth. Each plot is titled with the isolate name only.
    coveragePlotInputs = remapSummaries.consensus
        .map { sample_id, assembler, consensus_fasta -> tuple(sample_id, assembler) }
        .combine(bwaReferenceCoverage.depth_tsv, by: 0)
        .map { sample_id, assembler, depth_tsv -> tuple(sample_id, assembler, depth_tsv) }

    coveragePlots = GENERATE_REFERENCE_COVERAGE_PLOTS(coveragePlotInputs)

    // Combine all per-isolate coverage plots into a single A4 PDF
    coveragePdfInputs = bwaReferenceCoverage.depth_tsv
        .toSortedList { left, right -> left[0] <=> right[0] }
        .map { rows ->
            tuple(
                rows.collect { it[0] },
                rows.collect { it[1] },
            )
        }

    coveragePdf = GENERATE_COVERAGE_PLOTS_PDF(coveragePdfInputs)

    // Combine all data needed for counting: consensus FASTA, consensus/reference BAMs, and depleted reads
    countingInputs = remapSummaries.consensus
        .combine(consensusMappedBams.mapped_bam, by: [0, 1])
        .map {
            sample_id,
            assembler,
            consensus_fasta,
            consensus_bam,
            consensus_bai ->
                tuple(sample_id, assembler, consensus_fasta, consensus_bam, consensus_bai)
        }
        .combine(referenceMappedBams.mapped_bam
            .map { sample_id, reference_bam, reference_bai -> tuple(sample_id, reference_bam) }, by: 0)
        .combine(human_depleted_reads, by: 0)
        .map {
            sample_id,
            assembler,
            consensus_fasta,
            consensus_bam,
            consensus_bai,
            reference_bam,
            read1,
            read2 ->
                tuple(
                    sample_id,
                    assembler,
                    consensus_fasta,
                    consensus_bam,
                    reference_bam,
                    read1,
                    read2
                )
        }

    readCountSummaries = COUNT_BOWTIE2_MAPPED_READS(countingInputs)

    mergedReadCounts = MERGE_READ_COUNTS(readCountSummaries.comparison_tsv.collect())

    selectedCandidates = COMPARE_TAXONOMY_CANDIDATES(
        remapSummaries.remap_summary
            .map { sample_id, assembler, summary_tsv, summary_json -> summary_tsv }
            .collect()
    )

    selectedResults = EMIT_SELECTED_TAXONOMY_RESULTS(selectedCandidates.selected_candidates)

    multiqcInputs = PREPARE_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_MULTIQC_INPUTS(
        methodsFile,
        diagramFile,
        referenceManifestFile,
        combinedAssemblies
            .map { sample_id, assembler, assembly_fasta, summary_tsv, summary_json -> summary_tsv }
            .collect(),
        screenedAssemblies.summary
            .map { sample_id, assembler, summary_tsv, summary_json -> summary_tsv }
            .collect(),
        screenedAssemblies.draft_reference
            .map { sample_id, assembler, draft_fasta, draft_summary_tsv, draft_summary_json -> draft_summary_tsv }
            .collect(),
        remapSummaries.remap_summary
            .map { sample_id, assembler, summary_tsv, summary_json -> summary_tsv }
            .collect(),
        selectedCandidates.selected_candidates,
        coveragePlots.coverage_plot
            .map { sample_id, assembler, svg -> svg }
            .collect(),
    )

    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.coverage_plots_html,
            multiqcInputs.locations_tsv,
            multiqcInputs.taxonomy_summary_tsv,
            multiqcInputs.metaspades_taxonomy_summary_tsv,
            multiqcInputs.contig_summary_tsv,
            multiqcInputs.metaspades_contig_summary_tsv,
            multiqcInputs.assembly_comparison_tsv,
            multiqcInputs.metaspades_assembly_comparison_tsv,
            multiqcInputs.coverage_summary_tsv,
            multiqcInputs.metaspades_coverage_summary_tsv,
            multiqcInputs.selection_summary_tsv,
            multiqcInputs.metaspades_results_tsv,
            multiqcInputs.software_versions_tsv,
            mergedReadCounts.merged_tsv,
        )
        .collect()

    multiqcReport = RUN_TAXONOMY_ASSEMBLY_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
    )

    emit:
    contig_hits = screenedAssemblies.contig_hits
    coverage_plots = coveragePlots.coverage_plot
    coverage_pdf = coveragePdf.coverage_pdf
    selected_candidates = selectedCandidates.selected_candidates
    final_status = selectedCandidates.final_status
    selected_results = selectedResults.selected_results
    merged_read_counts = mergedReadCounts.merged_tsv
    multiqc_report = multiqcReport.report_html
}

workflow RUN_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION {
    main:
    validateAssemblyAndContigsParams()

    manifestFile = file(runtimeRelativePath(params.taxonomy_assembly_manifest.toString()))
    if (!manifestFile.exists()) {
        error("Assembly-and-contigs manifest `${params.taxonomy_assembly_manifest}` was not found.")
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

    core = ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_CORE(humanDepletedReads, trimmedReads)

    emit:
    validated_manifest = validatedManifest
    contig_hits = core.contig_hits
    coverage_plots = core.coverage_plots
    coverage_pdf = core.coverage_pdf
    selected_candidates = core.selected_candidates
    final_status = core.final_status
    selected_results = core.selected_results
    multiqc_report = core.multiqc_report
}
