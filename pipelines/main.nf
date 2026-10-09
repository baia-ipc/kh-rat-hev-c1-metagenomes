/*
 * Run the full pipeline entrypoint.
 *
 * Method:
 * - reads the reference manifest
 * - checks whether required reference assets are available
 * - calls `PREP_REFDATA` when references are missing and auto-preparation is enabled
 * - calls `PREP_TREE_REFDATA` when tree reference sequences are missing
 * - runs the shared input-QC workflow after the reference gate succeeds
 * - runs the shared host-depletion workflow on trimmed reads
 * - runs pairwise identity on the genome tree's alignment and tree, after
 *   phylogenetic analysis, unless `params.pairwise_identity_in_main` is false
 * - builds the per-gene trees once the genome tree and the curated annotation
 *   are published, unless `params.genes_tree_in_main` is false
 *
 * Usage:
 *   Run this file as the top-level pipeline interface, directly or through a
 *   repository wrapper.
 *
 */
nextflow.enable.dsl = 2

include { PREP_REFDATA } from './workflows/refdata_prep_workflow'
include { PREP_TREE_REFDATA } from './workflows/tree_refdata_prep_workflow'
include { RUN_INPUT_QC } from './workflows/input_qc_workflow'
include { HOST_DEPLETION_CORE } from './workflows/host_depletion_workflow'
include { ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_CORE } from './workflows/assembly_and_contigs_taxonomy_selection_workflow'
include { PHYLOGENETIC_ANALYSIS } from './workflows/phylogenetic_analysis_workflow'
include { POLISHING_AND_ANNOTATION } from './workflows/polishing_and_annotation_workflow'
include { VARIANT_ANALYSIS } from './workflows/variant_analysis_workflow'
include { PAIRWISE_IDENTITY; resolveSampleMetadata } from './workflows/pairwise_identity_workflow'
include { GENES_TREE; resolveCombinedFasta; resolveSubmissionDir } from './workflows/genes_tree_workflow'

def repoRootDir() {
    new File(projectDir.toString(), '..').canonicalFile
}

def runtimePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString())
}

def readReferenceManifest() {
    def manifestFile = runtimePath(params.reference_manifest)
    if (!manifestFile.exists()) {
        error("Reference manifest `${params.reference_manifest}` was not found under the run workspace.")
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

def missingReferenceRows(List<Map> rows) {
    def refdataRoot = runtimePath(params.refdata_dir)
    rows.findAll { row ->
        def targetDir = new File(refdataRoot, row.reference_id)
        !targetDir.exists() || !targetDir.isDirectory() || ((targetDir.listFiles() ?: []) as List).isEmpty()
    }
}

def treeRefdataMissing() {
    def treeDir = runtimePath(params.tree_refdata_dir)
    !treeDir.exists() || !treeDir.isDirectory() || ((treeDir.listFiles() ?: []) as List).isEmpty()
}

workflow MAIN_PIPELINE {
    main:
    def manifestRows = readReferenceManifest()
    def missingRows = missingReferenceRows(manifestRows)

    if (missingRows) {
        def missingSummary = missingRows.collect { "${it.reference_id} (${it.accession})" }.join(', ')
        if (params.auto_prepare_refdata) {
            log.info "Missing reference assets under `${params.refdata_dir}`: ${missingSummary}. Running refdata prep first."
            PREP_REFDATA()
        } else {
            error(
                "Missing reference assets under `${params.refdata_dir}`: ${missingSummary}. " +
                "Either set `params.auto_prepare_refdata = true` or point `params.refdata_dir` to a run-visible directory " +
                "containing the reference-ID-based folders expected by the manifest `${params.reference_manifest}`."
            )
        }
    } else {
        log.info "All reference assets required by `${params.reference_manifest}` are already available under `${params.refdata_dir}`. Skipping refdata prep."
    }

    if (treeRefdataMissing()) {
        log.info "Tree reference sequences not found under `${params.tree_refdata_dir}`. Running tree refdata prep."
        PREP_TREE_REFDATA()
    } else {
        log.info "Tree reference sequences already available under `${params.tree_refdata_dir}`. Skipping tree refdata prep."
    }

    log.info "Standalone analyses and the main pipeline share the same run-local output contract. Refdata stays under `${params.refdata_dir}`."
    log.info 'Launching the shared input-QC workflow from the main pipeline.'
    inputQc = RUN_INPUT_QC()
    log.info 'Launching the shared host-depletion workflow from the main pipeline.'
    hostDepletion = HOST_DEPLETION_CORE(inputQc.trimmed_reads, inputQc.fastp_json)
    log.info 'Launching the assembly-and-contigs-taxonomy-selection workflow from the main pipeline.'
    assemblyTaxonomy = ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_CORE(hostDepletion.human_depleted_reads, inputQc.trimmed_reads)
    log.info 'Launching the polishing-and-annotation workflow from the main pipeline.'
    polishingAnnotation = POLISHING_AND_ANNOTATION(assemblyTaxonomy.selected_candidates)
    log.info 'Launching the phylogenetic-analysis workflow on the frame-restored consensuses.'
    phylogeny = PHYLOGENETIC_ANALYSIS(polishingAnnotation.corrected_candidates_tsv, params.tree_refdata_dir)
    if (params.pairwise_identity_in_main) {
        log.info "Launching pairwise identity on the genome tree's alignment and tree."
        PAIRWISE_IDENTITY(phylogeny.alignment, phylogeny.tree_newick, resolveSampleMetadata())
    }
    if (params.genes_tree_in_main) {
        log.info 'Launching the per-gene trees once the genome tree and curated annotation are published.'
        // Gene trees read files stage 6 and 7 publish; wait until both have produced them.
        geneTreeReady = phylogeny.tree_newick.combine(polishingAnnotation.curated_gff.collect().map { _gffs -> true })
        GENES_TREE(
            geneTreeReady.map { _ready -> resolveCombinedFasta() },
            geneTreeReady.map { _ready -> resolveSubmissionDir() }
        )
    }
    log.info 'Launching the variant-analysis workflow on the frame-restored consensuses.'
    VARIANT_ANALYSIS(polishingAnnotation.corrected_consensus, polishingAnnotation.reference_features_tsv, polishingAnnotation.corrected_candidates_tsv)
}

workflow {
    MAIN_PIPELINE()
}
