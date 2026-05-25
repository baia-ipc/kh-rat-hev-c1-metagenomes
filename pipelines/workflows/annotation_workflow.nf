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
include { EXTRACT_REFERENCE_GFF }           from '../modules/extract_reference_gff'
include { RUN_PROKKA }                      from '../modules/run_prokka'
include { RUN_LIFTOFF }                     from '../modules/run_liftoff'
include { RUN_TBLASTN_PROJECTION }          from '../modules/run_tblastn_projection'
include { RUN_SYNTENY_PROJECTION }          from '../modules/run_synteny_projection'
include { BUILD_FEATURE_PRESENCE_TABLE }    from '../modules/build_feature_presence_table'
include { BUILD_COORDINATE_PRESENCE_TABLE } from '../modules/build_coordinate_presence_table'
include { BUILD_FINAL_GFF }                 from '../modules/build_final_gff'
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
    referenceGff = EXTRACT_REFERENCE_GFF(referenceGenBank.genbank)

    // 2. Resolve the reference FASTA (already fetched by refdata_prep)
    referenceFastaFile = file(runtimeRelativePath("${params.refdata_dir}/${params.annotation_reference_id}/${params.annotation_reference_accession}.fasta"))
    if (!referenceFastaFile.exists()) {
        error("Reference FASTA `${referenceFastaFile}` not found. Run refdata_prep or set params.refdata_dir.")
    }
    referenceFastaCh = Channel.fromPath(referenceFastaFile.toString()).collect()

    // 3. Flatten selected candidates into per-sample (sample_id, assembler, consensus_fasta)
    consensiTuples = selected_candidates_tsv.flatMap { tsv -> readSelectedConsensiTuples(tsv) }
    consensiPerSample = consensiTuples

    // 4. Annotate each consensus with Prokka (supplementary de-novo CDS calling)
    prokkaResults = RUN_PROKKA(consensiPerSample, referenceProteins.proteins_faa)

    // 5. Coordinate-aware annotation (Liftoff, tBLASTn, synteny projection)
    liftoffResults = RUN_LIFTOFF(consensiPerSample, referenceFastaCh, referenceGff.gff)
    tblastnResults = RUN_TBLASTN_PROJECTION(
        consensiPerSample,
        referenceProteins.proteins_faa,
        referenceProteins.features_tsv
    )
    syntenyResults = RUN_SYNTENY_PROJECTION(
        consensiPerSample,
        referenceFastaCh,
        referenceProteins.features_tsv
    )

    // 6. Build the supplementary Prokka matrix
    presenceTable = BUILD_FEATURE_PRESENCE_TABLE(
        referenceProteins.features_tsv,
        prokkaResults.gff.collect()
    )

    // 7. Build the master coordinate-aware tables
    coordinateTable = BUILD_COORDINATE_PRESENCE_TABLE(
        referenceProteins.features_tsv,
        liftoffResults.summary.collect(),
        tblastnResults.summary.collect(),
        syntenyResults.feature_summary.collect(),
        syntenyResults.sample_summary.collect()
    )

    // 7b. Build the final per-sample annotation GFF (Liftoff + tBLASTn rescue)
    liftoffByKey = liftoffResults.liftoff_result
        .map { sid, asm, gff, unmapped, summary -> tuple(sid, asm, gff, summary) }
    tblastnByKey = tblastnResults.tblastn_result
        .map { sid, asm, hits, summary -> tuple(sid, asm, hits, summary) }
    finalGffInputs = consensiPerSample
        .map { sid, asm, fasta -> tuple(sid, asm, fasta) }
        .join(liftoffByKey, by: [0, 1])
        .join(tblastnByKey, by: [0, 1])
        .map { sid, asm, fasta, liftoff_gff, liftoff_summary, tblastn_hits, tblastn_summary ->
            tuple(sid, asm, fasta, liftoff_gff, liftoff_summary, tblastn_hits, tblastn_summary)
        }
    finalGffs = BUILD_FINAL_GFF(finalGffInputs, referenceProteins.features_tsv)

    // 8. Prepare MultiQC inputs
    multiqcInputs = PREPARE_ANNOTATION_MULTIQC_INPUTS(
        methodsFile,
        diagramFile,
        referenceProteins.features_tsv,
        presenceTable.feature_presence_mqc_tsv,
        presenceTable.per_sample_summary_mqc_tsv,
        coordinateTable.presence_mqc_tsv,
        coordinateTable.gene_order_mqc_tsv
    )

    // 9. Stage MultiQC inputs and render the report
    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.software_versions_tsv,
            multiqcInputs.feature_presence_mqc_tsv,
            multiqcInputs.per_sample_summary_mqc_tsv,
            multiqcInputs.coordinate_presence_mqc_tsv,
            multiqcInputs.gene_order_mqc_tsv,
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
    reference_gff          = referenceGff.gff
    prokka_gff             = prokkaResults.gff
    feature_presence_tsv   = presenceTable.feature_presence_tsv
    per_sample_summary_tsv = presenceTable.per_sample_summary_tsv
    coordinate_presence_tsv = coordinateTable.presence_tsv
    coordinate_presence_detail_tsv = coordinateTable.presence_detail_tsv
    gene_order_tsv         = coordinateTable.gene_order_tsv
    final_gff              = finalGffs.final_gff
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
    reference_gff          = ANNOTATION_CORE.out.reference_gff
    prokka_gff             = ANNOTATION_CORE.out.prokka_gff
    feature_presence_tsv   = ANNOTATION_CORE.out.feature_presence_tsv
    per_sample_summary_tsv = ANNOTATION_CORE.out.per_sample_summary_tsv
    coordinate_presence_tsv = ANNOTATION_CORE.out.coordinate_presence_tsv
    coordinate_presence_detail_tsv = ANNOTATION_CORE.out.coordinate_presence_detail_tsv
    gene_order_tsv         = ANNOTATION_CORE.out.gene_order_tsv
    final_gff              = ANNOTATION_CORE.out.final_gff
    multiqc_report         = ANNOTATION_CORE.out.multiqc_report
}
