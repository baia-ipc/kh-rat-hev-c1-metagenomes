/*
 * Annotate per-sample consensus sequences with Prokka, using HEV-C1 as reference.
 *
 * Method:
 * - flattens the assembly step's `selected_candidates.tsv` into a per-sample
 *   `(sample_id, assembler, consensus_fasta)` channel
 * - fetches the HEV-C1 reference annotation (NC_038504.1) from NCBI EUtils and
 *   extracts proteins and feature metadata
 * - runs Prokka on each consensus with the HEV-C1 protein set as `--proteins`
 * - builds a per-feature presence matrix (rows: consensi, columns: reference
 *   features, X if the sample's Prokka annotation contains a CDS labelled with
 *   that reference gene name)
 * - emits a MultiQC report
 *
 * Usage:
 *   `ANNOTATION_CORE(selected_candidates_tsv)` chains the workflow from
 *   upstream; `RUN_ANNOTATION()` resolves the candidates TSV from the run
 *   directory.
 *
 */
nextflow.enable.dsl = 2

include { FETCH_HEV_C1_GENBANK }            from '../modules/fetch_hev_c1_genbank'
include { EXTRACT_REFERENCE_PROTEINS }      from '../modules/extract_reference_proteins'
include { RUN_PROKKA }                      from '../modules/run_prokka'
include { BUILD_FEATURE_PRESENCE_TABLE }    from '../modules/build_feature_presence_table'
include { PREPARE_ANNOTATION_MULTIQC_INPUTS } from '../modules/prepare_annotation_multiqc_inputs'
include { RUN_ANNOTATION_MULTIQC_REPORT }   from '../modules/run_annotation_multiqc_report'


def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

def readSelectedConsensiTuples(selectedCandidatesTsv) {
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
        def primary = file(runtimeRelativePath(consensusRel))
        def consensusPath = primary
        if (!consensusPath.exists() || consensusPath.size() == 0) {
            def filename = new File(consensusRel).name
            def fallback = file(runtimeRelativePath("results/consensus/${filename}"))
            if (fallback.exists() && fallback.size() > 0) {
                consensusPath = fallback
            } else {
                log.warn "Skipping sample `${fields[sampleIdx]}` because consensus FASTA `${primary}` (and `${fallback}`) is missing or empty."
                return
            }
        }
        tuples << [fields[sampleIdx].trim(), fields[assemblerIdx].trim(), consensusPath]
    }
    return tuples
}


def resolveSelectedCandidatesTsv() {
    if (params.containsKey('annotation_selected_candidates_tsv') && params.annotation_selected_candidates_tsv) {
        def explicit = file(runtimeRelativePath(params.annotation_selected_candidates_tsv.toString()))
        if (!explicit.exists()) {
            error("Configured `annotation_selected_candidates_tsv` does not exist: ${explicit}")
        }
        return explicit
    }
    def candidates = [
        params.taxonomy_assembly_metrics_dir,
        'outs/4b_assembly_and_contigs_taxonomy_selection/6_metrics',
        'outs/4a_reads_taxonomy_selection_and_assembly/6_metrics',
    ].findAll { it != null }.collect { dir ->
        file(runtimeRelativePath("${dir}/selected_candidates.tsv"))
    }
    def existing = candidates.find { it.exists() }
    if (!existing) {
        error(
            "Could not find `selected_candidates.tsv` under any of the known " +
            "assembly-step metrics directories: ${candidates.collect { it.toString() }.join(', ')}. " +
            "Either run the taxonomy-assembly step first or set `params.annotation_selected_candidates_tsv`."
        )
    }
    return existing
}


workflow ANNOTATION_CORE {
    take:
    selected_candidates_tsv

    main:
    methodsFile = file(codeRelativePath(params.annotation_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.annotation_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.annotation_multiqc_config.toString()))

    if (!methodsFile.exists()) {
        error("Annotation methods file `${params.annotation_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Annotation workflow diagram `${params.annotation_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Annotation MultiQC config `${params.annotation_multiqc_config}` was not found.")
    }

    // 1. Fetch and parse the HEV-C1 reference annotation
    referenceGenBank = FETCH_HEV_C1_GENBANK()
    referenceProteins = EXTRACT_REFERENCE_PROTEINS(referenceGenBank.genbank)

    // 2. Flatten selected candidates into per-sample (sample_id, assembler, consensus_fasta)
    consensiTuples = selected_candidates_tsv.flatMap { tsv -> readSelectedConsensiTuples(tsv) }
    consensiPerSample = consensiTuples

    // 3. Annotate each consensus with Prokka
    prokkaResults = RUN_PROKKA(consensiPerSample, referenceProteins.proteins_faa)

    // 4. Build the presence matrix
    presenceTable = BUILD_FEATURE_PRESENCE_TABLE(
        referenceProteins.features_tsv,
        prokkaResults.gff.collect()
    )

    // 5. Prepare MultiQC inputs
    multiqcInputs = PREPARE_ANNOTATION_MULTIQC_INPUTS(
        methodsFile,
        diagramFile,
        referenceProteins.features_tsv,
        presenceTable.feature_presence_mqc_tsv,
        presenceTable.per_sample_summary_mqc_tsv
    )

    // 6. Stage MultiQC inputs and render the report
    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.software_versions_tsv,
            multiqcInputs.feature_presence_mqc_tsv,
            multiqcInputs.per_sample_summary_mqc_tsv,
        )
        .collect()

    multiqcReport = RUN_ANNOTATION_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
        params.annotation_multiqc_report_name
    )

    emit:
    reference_genbank      = referenceGenBank.genbank
    reference_features_tsv = referenceProteins.features_tsv
    reference_proteins_faa = referenceProteins.proteins_faa
    prokka_gff             = prokkaResults.gff
    feature_presence_tsv   = presenceTable.feature_presence_tsv
    per_sample_summary_tsv = presenceTable.per_sample_summary_tsv
    multiqc_report         = multiqcReport.report_html
}


workflow RUN_ANNOTATION {
    main:
    selectedCandidatesTsv = resolveSelectedCandidatesTsv()
    log.info "Annotating consensi listed in `${selectedCandidatesTsv}`."
    ANNOTATION_CORE(Channel.of(selectedCandidatesTsv))

    emit:
    reference_genbank      = ANNOTATION_CORE.out.reference_genbank
    reference_features_tsv = ANNOTATION_CORE.out.reference_features_tsv
    reference_proteins_faa = ANNOTATION_CORE.out.reference_proteins_faa
    prokka_gff             = ANNOTATION_CORE.out.prokka_gff
    feature_presence_tsv   = ANNOTATION_CORE.out.feature_presence_tsv
    per_sample_summary_tsv = ANNOTATION_CORE.out.per_sample_summary_tsv
    multiqc_report         = ANNOTATION_CORE.out.multiqc_report
}
