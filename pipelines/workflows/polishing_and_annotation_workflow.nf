/*
 * Polish and annotate per-sample consensus sequences, using HEV-C1 as reference.
 *
 * Restores CDS reading frames (MACSE), curates features for NCBI, and repoints
 * the candidates table at the corrected consensuses so the downstream phylogeny
 * runs on the final sequences.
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
 *   `POLISHING_AND_ANNOTATION(selected_candidates_tsv)` chains the workflow from
 *   upstream; `RUN_POLISHING_AND_ANNOTATION()` resolves the candidates TSV from
 *   the run directory.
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
include { RESTORE_CDS_FRAMES }              from '../modules/restore_cds_frames'
include { CURATE_CDS_ANNOTATIONS }          from '../modules/curate_cds_annotations'
include { GFF_TO_NCBI_TBL }                 from '../modules/gff_to_ncbi_tbl'
include { BUNDLE_SUBMISSION }               from '../modules/bundle_submission'
include { BUILD_SRA_METADATA }              from '../modules/build_sra_metadata'
include { BUILD_CORRECTED_CANDIDATES }      from '../modules/build_corrected_candidates'
include { PREPARE_POLISHING_AND_ANNOTATION_MULTIQC_INPUTS } from '../modules/prepare_polishing_and_annotation_multiqc_inputs'
include { RUN_POLISHING_AND_ANNOTATION_MULTIQC_REPORT }   from '../modules/run_polishing_and_annotation_multiqc_report'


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


def readSelectedDepthFiles(selectedCandidatesTsv) {
    // Resolve the per-base depth tables referenced by the candidates so the
    // submission coverage gate can be applied. Missing files are skipped (the
    // bundle then falls back to the annotation-only prerequisite).
    def manifestFile = selectedCandidatesTsv instanceof File ? selectedCandidatesTsv : new File(selectedCandidatesTsv.toString())
    def lines = manifestFile.readLines().findAll { it.trim() }
    if (lines.size() < 2) {
        return []
    }
    def header = lines.first().split('\t', -1) as List
    def statusIdx = header.indexOf('Status')
    def depthIdx = header.indexOf('Depth TSV')
    if (depthIdx < 0) {
        return []
    }
    def depthFiles = []
    lines.tail().each { line ->
        def fields = line.split('\t', -1)
        if (fields.size() <= depthIdx) {
            return
        }
        if (statusIdx >= 0 && fields[statusIdx].trim() != 'ok') {
            return
        }
        def depthRel = fields[depthIdx].trim()
        if (!depthRel) {
            return
        }
        def depthPath = file(runtimeRelativePath(depthRel))
        if (depthPath.exists() && depthPath.size() > 0) {
            depthFiles << depthPath
        }
    }
    return depthFiles
}


def resolveSelectedCandidatesTsv() {
    if (params.containsKey('polishing_and_annotation_selected_candidates_tsv') && params.polishing_and_annotation_selected_candidates_tsv) {
        def explicit = file(runtimeRelativePath(params.polishing_and_annotation_selected_candidates_tsv.toString()))
        if (!explicit.exists()) {
            error("Configured `polishing_and_annotation_selected_candidates_tsv` does not exist: ${explicit}")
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
            "Either run the taxonomy-assembly step first or set `params.polishing_and_annotation_selected_candidates_tsv`."
        )
    }
    return existing
}


workflow POLISHING_AND_ANNOTATION {
    take:
    selected_candidates_tsv

    main:
    methodsFile = file(codeRelativePath(params.polishing_and_annotation_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.polishing_and_annotation_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.polishing_and_annotation_multiqc_config.toString()))

    if (!methodsFile.exists()) {
        error("Annotation methods file `${params.polishing_and_annotation_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Annotation workflow diagram `${params.polishing_and_annotation_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Annotation MultiQC config `${params.polishing_and_annotation_multiqc_config}` was not found.")
    }

    // 1. Fetch and parse the HEV-C1 reference annotation
    referenceGenBank = FETCH_HEV_C1_GENBANK()
    referenceProteins = EXTRACT_REFERENCE_PROTEINS(referenceGenBank.genbank)
    referenceGff = EXTRACT_REFERENCE_GFF(referenceGenBank.genbank)

    // 2. Resolve the reference FASTA (already fetched by refdata_prep)
    referenceFastaFile = file(runtimeRelativePath("${params.refdata_dir}/${params.polishing_and_annotation_reference_id}/${params.polishing_and_annotation_reference_accession}.fasta"))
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

    // 7c. Prepare GenBank submission: restore CDS reading frames (MACSE),
    //     curate features with codon_start/partial flags, and emit a .tbl
    correctedConsensi = RESTORE_CDS_FRAMES(
        consensiPerSample,
        referenceFastaCh,
        referenceGff.gff
    )
    curatedAnnotations = CURATE_CDS_ANNOTATIONS(
        correctedConsensi.corrected_fasta,
        referenceProteins.proteins_faa,
        referenceProteins.features_tsv
    )
    submissionTables = GFF_TO_NCBI_TBL(curatedAnnotations.curated_gff)

    // 7d. Bundle the final sequences + feature tables for NCBI submission,
    //     keeping only annotated genomes with sufficient breadth at depth.
    submissionDepthFiles = selected_candidates_tsv
        .flatMap { tsv -> readSelectedDepthFiles(tsv) }
        .collect()
        .ifEmpty([])
    submissionMetadata = file(runtimeRelativePath(params.input_qc_manifest.toString()))
    submissionBundle = BUNDLE_SUBMISSION(
        correctedConsensi.corrected_fasta.map { sid, asm, fasta -> fasta }.collect(),
        submissionTables.tbl.map { sid, asm, tbl -> tbl }.collect(),
        submissionDepthFiles,
        submissionMetadata
    )

    // 7e. Build the SRA submission metadata tables for the raw input reads.
    sraMetadata = BUILD_SRA_METADATA(submissionMetadata)

    // 7f. Repoint the candidates table at the corrected consensuses so the
    //     downstream phylogeny runs on the final (frame-restored) sequences.
    correctedCandidates = BUILD_CORRECTED_CANDIDATES(
        selected_candidates_tsv,
        correctedConsensi.corrected_fasta.map { sid, asm, fasta -> fasta }.collect()
    )

    // 8. Prepare MultiQC inputs
    multiqcInputs = PREPARE_POLISHING_AND_ANNOTATION_MULTIQC_INPUTS(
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

    multiqcReport = RUN_POLISHING_AND_ANNOTATION_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
        params.polishing_and_annotation_multiqc_report_name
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
    corrected_consensus    = correctedConsensi.corrected_fasta
    corrected_candidates_tsv = correctedCandidates.tsv
    frame_changes_tsv      = correctedConsensi.changes
    curated_gff            = curatedAnnotations.curated_gff
    curation_tsv           = curatedAnnotations.curation
    submission_tbl         = submissionTables.tbl
    submission_fasta       = submissionBundle.fasta
    submission_bundle_tbl  = submissionBundle.tbl
    submission_src         = submissionBundle.src
    sra_biosample          = sraMetadata.biosample
    sra_metadata           = sraMetadata.sra
    multiqc_report         = multiqcReport.report_html
}


workflow RUN_POLISHING_AND_ANNOTATION {
    main:
    selectedCandidatesTsv = resolveSelectedCandidatesTsv()
    log.info "Annotating consensi listed in `${selectedCandidatesTsv}`."
    POLISHING_AND_ANNOTATION(Channel.of(selectedCandidatesTsv))

    emit:
    reference_genbank      = POLISHING_AND_ANNOTATION.out.reference_genbank
    reference_features_tsv = POLISHING_AND_ANNOTATION.out.reference_features_tsv
    reference_proteins_faa = POLISHING_AND_ANNOTATION.out.reference_proteins_faa
    reference_gff          = POLISHING_AND_ANNOTATION.out.reference_gff
    prokka_gff             = POLISHING_AND_ANNOTATION.out.prokka_gff
    feature_presence_tsv   = POLISHING_AND_ANNOTATION.out.feature_presence_tsv
    per_sample_summary_tsv = POLISHING_AND_ANNOTATION.out.per_sample_summary_tsv
    coordinate_presence_tsv = POLISHING_AND_ANNOTATION.out.coordinate_presence_tsv
    coordinate_presence_detail_tsv = POLISHING_AND_ANNOTATION.out.coordinate_presence_detail_tsv
    gene_order_tsv         = POLISHING_AND_ANNOTATION.out.gene_order_tsv
    final_gff              = POLISHING_AND_ANNOTATION.out.final_gff
    corrected_consensus    = POLISHING_AND_ANNOTATION.out.corrected_consensus
    corrected_candidates_tsv = POLISHING_AND_ANNOTATION.out.corrected_candidates_tsv
    frame_changes_tsv      = POLISHING_AND_ANNOTATION.out.frame_changes_tsv
    curated_gff            = POLISHING_AND_ANNOTATION.out.curated_gff
    curation_tsv           = POLISHING_AND_ANNOTATION.out.curation_tsv
    submission_tbl         = POLISHING_AND_ANNOTATION.out.submission_tbl
    submission_fasta       = POLISHING_AND_ANNOTATION.out.submission_fasta
    submission_bundle_tbl  = POLISHING_AND_ANNOTATION.out.submission_bundle_tbl
    submission_src         = POLISHING_AND_ANNOTATION.out.submission_src
    sra_biosample          = POLISHING_AND_ANNOTATION.out.sra_biosample
    sra_metadata           = POLISHING_AND_ANNOTATION.out.sra_metadata
    multiqc_report         = POLISHING_AND_ANNOTATION.out.multiqc_report
}
