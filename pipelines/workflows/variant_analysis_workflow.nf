/*
 * Call ORF-level substitutions and indels for every sample against the
 * HEV-C1 reference, combine and summarize across the cohort, then compare
 * against known HEV-C1 diversity (36 reference genomes from the tree panel).
 *
 * Method:
 * - per sample, aligns the submitted consensus to the reference and calls
 *   variants restricted to ORF1/ORF2/ORF3 (CALL_ORF_VARIANTS)
 * - concatenates all per-sample tables into two cohort-wide tables
 *   (AGGREGATE_ORF_VARIANTS), then collapses those into a per-sample x
 *   per-ORF summary (SUMMARIZE_ORF_VARIANTS)
 * - reuses the same calling/aggregation modules for the 36 HEV-C1 tree
 *   reference genomes (filtered from tree_ref_accessions.tsv), then compares
 *   every sample substitution against that background set
 *   (COMPARE_ORF_VARIANTS_TO_C1_REFERENCES), summarizing shared/unshared
 *   counts and compact unshared-variant labels
 * - finds the variants carried by every sample (FIND_SHARED_VARIANTS) and
 *   checks each shared substitution against a configured subset of the C1
 *   references (COMPARE_SHARED_VARIANTS_TO_C1_REFERENCES)
 * - one MultiQC report is generated once, after both the sample calling and
 *   the C1-reference comparison have finished, covering all of it in a
 *   single file (matches HPV's own variant_analysis.nf pattern: one
 *   workflow, optional/extra steps feed into one shared report call, not a
 *   separate report per step)
 *
 * Usage:
 *   Import `VARIANT_ANALYSIS` and pass it polishing_and_annotation's
 *   corrected_consensus and reference_features_tsv outputs.
 *
 */
nextflow.enable.dsl = 2

include { CALL_ORF_VARIANTS } from '../modules/call_orf_variants'
include { CALL_ORF_VARIANTS as CALL_ORF_VARIANTS_FOR_C1_REFERENCE } from '../modules/call_orf_variants'
include { AGGREGATE_ORF_VARIANTS } from '../modules/aggregate_orf_variants'
include { AGGREGATE_ORF_VARIANTS as AGGREGATE_C1_REFERENCE_ORF_VARIANTS } from '../modules/aggregate_orf_variants'
include { SUMMARIZE_ORF_VARIANTS } from '../modules/summarize_orf_variants'
include { COMPARE_ORF_VARIANTS_TO_C1_REFERENCES } from '../modules/compare_orf_variants_to_c1_references'
include { SUMMARIZE_NOVEL_C1_VARIANTS } from '../modules/summarize_novel_c1_variants'
include { SUMMARIZE_C1_COMPARISON_COUNTS } from '../modules/summarize_c1_comparison_counts'
include { FIND_SHARED_VARIANTS } from '../modules/find_shared_variants'
include { COMPARE_SHARED_VARIANTS_TO_C1_REFERENCES } from '../modules/compare_shared_variants_to_c1_references'
include { COMPARE_SHARED_AA_TO_C1_REFERENCES } from '../modules/compare_shared_aa_to_c1_references'
include { PREPARE_C1_COMPARISON_MULTIQC_INPUTS } from '../modules/prepare_c1_comparison_multiqc_inputs'
include { RUN_VARIANT_ANALYSIS_MULTIQC_REPORT } from '../modules/run_variant_analysis_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

def readC1ReferenceAccessions(accessionsTsv) {
    // tree_ref_accessions.tsv has Windows line endings; strip \r explicitly
    // rather than relying on readLines() to have already handled it, since
    // a stray \r left on the last field would silently break the genotype
    // match (`hev-c1\r` != `hev-c1`).
    def manifestFile = accessionsTsv instanceof File ? accessionsTsv : new File(accessionsTsv.toString())
    def lines = manifestFile.readLines().collect { it.replace('\r', '') }.findAll { it.trim() }
    if (lines.size() < 2) {
        return []
    }
    def header = lines.first().split('\t', -1) as List
    def accessionIdx = header.indexOf('accession')
    def genotypeIdx = header.indexOf('genotype')
    if (accessionIdx < 0 || genotypeIdx < 0) {
        error("`${manifestFile}` is missing one of the required columns: accession, genotype.")
    }
    lines.tail()
        .collect { line -> line.split('\t', -1) }
        .findAll { fields -> fields.size() > genotypeIdx && fields[genotypeIdx].trim() == 'hev-c1' }
        .collect { fields -> fields[accessionIdx].trim() }
}


def readCoverageBreadthBySample(candidatesTsv) {
    // "Reference coverage breadth (%)" per sample, from the same candidates
    // table used to build the consensus channel.
    def manifestFile = candidatesTsv instanceof File ? candidatesTsv : new File(candidatesTsv.toString())
    def lines = manifestFile.readLines().findAll { it.trim() }
    if (lines.size() < 2) {
        return [:]
    }
    def header = lines.first().split('\t', -1) as List
    def sampleIdx = header.indexOf('Sample')
    def breadthIdx = header.indexOf('Reference coverage breadth (%)')
    if (sampleIdx < 0 || breadthIdx < 0) {
        error("`${manifestFile}` is missing one of the required columns: Sample, Reference coverage breadth (%).")
    }
    def breadthBySample = [:]
    lines.tail().each { line ->
        def fields = line.split('\t', -1)
        if (fields.size() > breadthIdx) {
            breadthBySample[fields[sampleIdx].trim()] = fields[breadthIdx].trim() as Double
        }
    }
    return breadthBySample
}


workflow VARIANT_ANALYSIS {
    take:
    corrected_consensus     // tuple(sample_id, assembler, path), from POLISHING_AND_ANNOTATION
    reference_features_tsv  // path, from POLISHING_AND_ANNOTATION
    candidates_tsv           // path, corrected_selected_candidates.tsv -- gates on coverage breadth

    main:
    methodsFile = file(codeRelativePath(params.variant_analysis_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.variant_analysis_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.variant_analysis_multiqc_config.toString()))
    envFile = file(codeRelativePath(params.variant_analysis_env.toString()))

    if (!methodsFile.exists()) {
        error("Variant analysis methods file `${params.variant_analysis_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Variant analysis workflow diagram `${params.variant_analysis_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Variant analysis MultiQC config `${params.variant_analysis_multiqc_config}` was not found.")
    }

    // Same reference polishing_and_annotation already resolves; not exposed
    // as one of its outputs, so resolved here the same way it is there.
    referenceFastaFile = file(runtimeRelativePath(
        "${params.refdata_dir}/${params.polishing_and_annotation_reference_id}/${params.polishing_and_annotation_reference_accession}.fasta"
    ))
    if (!referenceFastaFile.exists()) {
        error("Reference FASTA `${referenceFastaFile}` not found. Run refdata_prep or polishing_and_annotation first.")
    }
    referenceFastaCh = Channel.fromPath(referenceFastaFile.toString()).collect()

    // Exclude samples below the coverage-breadth threshold from cross-sample
    // variant calling. They were still assembled, QC'd and annotated
    // upstream (corrected_selected_candidates.tsv documents exactly why);
    // this only keeps them out of calling/aggregation/comparison here, same
    // as the tree and GenBank bundle already do independently.
    filteredConsensus = corrected_consensus
        .combine(candidates_tsv)
        .filter { sample_id, assembler, fasta, tsv ->
            def breadth = readCoverageBreadthBySample(tsv).get(sample_id)
            def keep = breadth != null && breadth >= params.variant_analysis_min_coverage_breadth
            if (!keep) {
                log.info "${sample_id}: coverage breadth ${breadth}% < ${params.variant_analysis_min_coverage_breadth}% -- excluded from variant analysis."
            }
            keep
        }
        .map { sample_id, assembler, fasta, tsv -> tuple(sample_id, assembler, fasta) }

    // --- Phase 1: per-sample ORF calling, aggregation, summary ---
    calls = CALL_ORF_VARIANTS(filteredConsensus, referenceFastaCh, reference_features_tsv, params.variant_analysis_calls_dir)

    aggregated = AGGREGATE_ORF_VARIANTS(
        calls.variants_tsv.collect(),
        calls.indels_tsv.collect(),
        params.variant_analysis_aggregate_dir
    )

    summary = SUMMARIZE_ORF_VARIANTS(aggregated.variants_tsv, aggregated.indels_tsv)

    shared = FIND_SHARED_VARIANTS(aggregated.variants_tsv, aggregated.indels_tsv)

    // --- Phase 2: C1 reference-panel calling, aggregation, comparison ---
    accessionsTsv = file(runtimeRelativePath(params.tree_ref_accessions.toString()))
    if (!accessionsTsv.exists()) {
        error("Tree reference accessions TSV `${params.tree_ref_accessions}` not found. Run tree_refdata_prep first.")
    }
    treeRefDir = file(runtimeRelativePath(params.tree_refdata_dir.toString()))
    if (!treeRefDir.isDirectory()) {
        error("Tree reference directory `${params.tree_refdata_dir}` not found. Run tree_refdata_prep first.")
    }

    c1Accessions = readC1ReferenceAccessions(accessionsTsv)
    if (!c1Accessions) {
        error("No `hev-c1` rows found in `${accessionsTsv}`.")
    }
    c1ReferenceTuples = Channel.fromList(c1Accessions).map { acc ->
        def fasta = file(new File(treeRefDir.toString(), "${acc}.fasta").canonicalPath)
        if (!fasta.exists()) {
            error("C1 reference FASTA `${fasta}` not found (accession `${acc}` from `${accessionsTsv}`).")
        }
        tuple(acc, 'reference', fasta)
    }

    referenceCalls = CALL_ORF_VARIANTS_FOR_C1_REFERENCE(
        c1ReferenceTuples, referenceFastaCh, reference_features_tsv,
        params.variant_analysis_c1_reference_calls_dir
    )

    referenceAggregated = AGGREGATE_C1_REFERENCE_ORF_VARIANTS(
        referenceCalls.variants_tsv.collect(),
        referenceCalls.indels_tsv.collect(),
        params.variant_analysis_c1_reference_aggregate_dir
    )

    comparison = COMPARE_ORF_VARIANTS_TO_C1_REFERENCES(aggregated.variants_tsv, referenceAggregated.variants_tsv)

    novelSummary = SUMMARIZE_NOVEL_C1_VARIANTS(comparison.comparison_tsv)
    comparisonCounts = SUMMARIZE_C1_COMPARISON_COUNTS(comparison.comparison_tsv)

    sharedVsC1Fastas = Channel.fromList(
        params.variant_analysis_shared_vs_c1_accessions.toString().tokenize(',')*.trim()
    ).map { acc ->
        def fasta = file(new File(treeRefDir.toString(), "${acc}.fasta").canonicalPath)
        if (!fasta.exists()) {
            error("C1 reference FASTA `${fasta}` not found (accession `${acc}` from `variant_analysis_shared_vs_c1_accessions`).")
        }
        fasta
    }.collect()

    sharedVsC1 = COMPARE_SHARED_VARIANTS_TO_C1_REFERENCES(
        shared.shared_tsv, comparison.comparison_tsv, referenceFastaCh, sharedVsC1Fastas
    )

    // Same shared substitutions and same reference set, compared on the
    // translated residue instead of the base: a different codon change can
    // give the same amino acid, which a nucleotide "No" does not rule out.
    sharedAaVsC1 = COMPARE_SHARED_AA_TO_C1_REFERENCES(
        shared.shared_tsv, referenceFastaCh, reference_features_tsv, sharedVsC1Fastas
    )

    // The shared-vs-C1 step emits every table in its output directory; the
    // per-reference summary and the per-accession tables are needed
    // separately, the latter pivoted into one matrix for the report.
    sharedVsC1Files = sharedVsC1.shared_vs_c1_tsvs.flatten()
    c1PerReferenceTsv = sharedVsC1Files
        .filter { f -> f.name == 'per_reference_summary.tsv' }
        .collect()
    vsC1AccessionTsvs = sharedVsC1Files
        .filter { f -> f.name.startsWith('shared_across_all_samples_vs_') }
        .collect()

    // --- One report, once, covering both phases ---
    multiqcInputs = PREPARE_C1_COMPARISON_MULTIQC_INPUTS(
        methodsFile, diagramFile, envFile,
        aggregated.variants_tsv, aggregated.indels_tsv, summary.summary_tsv,
        comparisonCounts.comparison_counts_tsv, novelSummary.novel_summary_tsv,
        shared.shared_tsv, shared.shared_summary_tsv,
        c1PerReferenceTsv, vsC1AccessionTsvs, sharedAaVsC1.shared_aa_vs_c1_tsv
    )

    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.software_versions_tsv,
            multiqcInputs.variants_mqc_tsv,
            multiqcInputs.indels_mqc_tsv,
            multiqcInputs.summary_mqc_tsv,
            multiqcInputs.c1_summary_mqc_tsv,
            multiqcInputs.unshared_mqc_tsv,
            multiqcInputs.shared_mqc_tsv,
            multiqcInputs.shared_summary_mqc_tsv,
            multiqcInputs.c1_per_reference_mqc_tsv,
            multiqcInputs.vs_c1_matrix_mqc_tsv,
            multiqcInputs.shared_aa_mqc_tsv,
        )
        .collect()

    multiqcReport = RUN_VARIANT_ANALYSIS_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
        params.variant_analysis_multiqc_report_name
    )

    emit:
    per_sample_variants       = calls.variants_tsv
    per_sample_indels         = calls.indels_tsv
    variants_tsv               = aggregated.variants_tsv
    indels_tsv                 = aggregated.indels_tsv
    summary_tsv                 = summary.summary_tsv
    c1_reference_variants_tsv = referenceAggregated.variants_tsv
    c1_reference_indels_tsv   = referenceAggregated.indels_tsv
    comparison_tsv            = comparison.comparison_tsv
    novel_summary_tsv         = novelSummary.novel_summary_tsv
    comparison_counts_tsv     = comparisonCounts.comparison_counts_tsv
    shared_tsv                = shared.shared_tsv
    shared_summary_tsv        = shared.shared_summary_tsv
    shared_vs_c1_tsvs         = sharedVsC1.shared_vs_c1_tsvs
    shared_aa_vs_c1_tsv       = sharedAaVsC1.shared_aa_vs_c1_tsv
    multiqc_report            = multiqcReport.report_html
}


def resolveVariantAnalysisCandidatesTsv() {
    // Prefer the frame-restored candidates emitted by polishing-and-annotation
    // (same preference order as phylogenetic_analysis_workflow.nf), so variant
    // calling runs on the same final sequences the tree and GenBank submission use.
    if (params.containsKey('variant_analysis_candidates_tsv') && params.variant_analysis_candidates_tsv) {
        def explicit = file(runtimeRelativePath(params.variant_analysis_candidates_tsv.toString()))
        if (!explicit.exists()) {
            error("Configured `variant_analysis_candidates_tsv` does not exist: ${explicit}")
        }
        return explicit
    }
    def corrected = file(runtimeRelativePath("${params.polishing_and_annotation_submission_dir}/corrected_selected_candidates.tsv"))
    if (corrected.exists()) {
        return corrected
    }
    def fallbacks = [
        params.taxonomy_assembly_metrics_dir,
        'outs/4b_assembly_and_contigs_taxonomy_selection/6_metrics',
        'outs/4a_reads_taxonomy_selection_and_assembly/6_metrics',
    ].findAll { it != null }.collect { dir -> file(runtimeRelativePath("${dir}/selected_candidates.tsv")) }
    def existing = fallbacks.find { it.exists() }
    if (!existing) {
        error(
            "Could not find a candidates TSV for variant analysis. Expected the " +
            "frame-restored `${params.polishing_and_annotation_submission_dir}/corrected_selected_candidates.tsv` " +
            "(run polishing-and-annotation first) or a raw `selected_candidates.tsv` under the assembly metrics dir."
        )
    }
    return existing
}


def readSelectedConsensiTuples(selectedCandidatesTsv) {
    // Same flattening logic as polishing_and_annotation_workflow.nf, duplicated
    // here (matching this codebase's convention of small per-workflow helpers
    // rather than a shared module) so this standalone entrypoint does not
    // depend on polishing_and_annotation's workflow file being included.
    def manifestFile = selectedCandidatesTsv instanceof File ? selectedCandidatesTsv : new File(selectedCandidatesTsv.toString())
    def lines = manifestFile.readLines().findAll { it.trim() }
    if (lines.size() < 2) {
        return []
    }
    def header = lines.first().split('\t', -1) as List
    def statusIdx = header.indexOf('Status')
    def sampleIdx = header.indexOf('Sample')
    def assemblerIdx = header.indexOf('Selected assembler')
    def consensusIdx = header.indexOf('Consensus FASTA')
    if ([statusIdx, sampleIdx, assemblerIdx, consensusIdx].any { it < 0 }) {
        error("`${manifestFile}` is missing one of the required columns: Sample, Selected assembler, Status, Consensus FASTA.")
    }
    def tuples = []
    lines.tail().each { line ->
        def fields = line.split('\t', -1)
        if (fields.size() <= consensusIdx) {
            return
        }
        def status = fields[statusIdx].trim()
        def consensusRel = fields[consensusIdx].trim()
        if (status != 'ok' || !consensusRel) {
            return
        }
        def consensusPath = file(runtimeRelativePath(consensusRel))
        if (!consensusPath.exists() || consensusPath.size() == 0) {
            log.warn "Skipping sample `${fields[sampleIdx]}` because consensus FASTA `${consensusPath}` is missing or empty."
            return
        }
        tuples << [fields[sampleIdx].trim(), fields[assemblerIdx].trim(), consensusPath]
    }
    return tuples
}


workflow RUN_VARIANT_ANALYSIS {
    main:
    candidatesTsv = resolveVariantAnalysisCandidatesTsv()
    log.info "Calling ORF variants for candidates listed in `${candidatesTsv}`."

    consensiTuples = readSelectedConsensiTuples(candidatesTsv)
    if (!consensiTuples) {
        error("No `ok` candidates with a usable consensus FASTA were found in `${candidatesTsv}`.")
    }
    correctedConsensus = Channel.fromList(consensiTuples)

    referenceFeaturesTsv = file(runtimeRelativePath(
        "${params.polishing_and_annotation_refcache_dir}/hev_c1_reference.features.tsv"
    ))
    if (!referenceFeaturesTsv.exists()) {
        error(
            "Reference features TSV `${referenceFeaturesTsv}` not found. Run " +
            "polishing-and-annotation first (it produces the reference ORF coordinates)."
        )
    }

    VARIANT_ANALYSIS(
        correctedConsensus,
        Channel.fromPath(referenceFeaturesTsv.toString()).collect(),
        Channel.fromPath(candidatesTsv.toString())
    )

    emit:
    per_sample_variants       = VARIANT_ANALYSIS.out.per_sample_variants
    per_sample_indels         = VARIANT_ANALYSIS.out.per_sample_indels
    variants_tsv               = VARIANT_ANALYSIS.out.variants_tsv
    indels_tsv                 = VARIANT_ANALYSIS.out.indels_tsv
    summary_tsv                 = VARIANT_ANALYSIS.out.summary_tsv
    c1_reference_variants_tsv = VARIANT_ANALYSIS.out.c1_reference_variants_tsv
    c1_reference_indels_tsv   = VARIANT_ANALYSIS.out.c1_reference_indels_tsv
    comparison_tsv            = VARIANT_ANALYSIS.out.comparison_tsv
    novel_summary_tsv         = VARIANT_ANALYSIS.out.novel_summary_tsv
    comparison_counts_tsv     = VARIANT_ANALYSIS.out.comparison_counts_tsv
    shared_tsv                = VARIANT_ANALYSIS.out.shared_tsv
    shared_summary_tsv        = VARIANT_ANALYSIS.out.shared_summary_tsv
    shared_vs_c1_tsvs         = VARIANT_ANALYSIS.out.shared_vs_c1_tsvs
    shared_aa_vs_c1_tsv       = VARIANT_ANALYSIS.out.shared_aa_vs_c1_tsv
    multiqc_report            = VARIANT_ANALYSIS.out.multiqc_report
}
