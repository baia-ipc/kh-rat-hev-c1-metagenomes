/*
 * Build a phylogeny per gene (ORF1/ORF2/ORF3) for the taxa in the genome tree.
 *
 * Method:
 * - fetches the tree references' own GenBank annotation
 * - extracts each gene from every taxon, using the curated annotation for the
 *   samples and the submitters' annotation for the references
 * - aligns, trims and infers a tree per gene with the settings the whole-genome
 *   phylogeny uses, so a topology that differs between a gene tree and the
 *   genome tree reflects the data rather than the method
 *
 * The genes run as independent branches of one channel, so Nextflow builds them
 * in parallel.
 *
 * Usage:
 *   Import `GENES_TREE` into entrypoints, or `RUN_GENES_TREE` to resolve the
 *   inputs from the run directory.
 *
 */
nextflow.enable.dsl = 2

include { FETCH_GENE_REFERENCE_ANNOTATIONS } from '../modules/fetch_gene_reference_annotations'
include { EXTRACT_GENE_SEQUENCES } from '../modules/extract_gene_sequences'
include { RUN_GENE_MAFFT_ALIGNMENT } from '../modules/run_gene_mafft_alignment'
include { RUN_GENE_TRIMAL_TRIMMING } from '../modules/run_gene_trimal_trimming'
include { RUN_GENE_IQTREE_INFERENCE } from '../modules/run_gene_iqtree_inference'


def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}


def resolveCombinedFasta() {
    // The genome tree is built from this file; reusing it keeps the gene trees
    // on the same sequences under the same taxon names.
    def combined = file(runtimeRelativePath(
        "${params.phylogenetic_analysis_combine_dir}/combined_sequences.fasta"))
    if (!combined.exists()) {
        error(
            "Could not find `${combined}`. Run phylogenetic-analysis first: the " +
            "per-gene trees are built from the same combined sequence set as the " +
            "whole-genome tree."
        )
    }
    return combined
}


def resolveSubmissionDir() {
    def submission = file(runtimeRelativePath(params.polishing_and_annotation_submission_dir.toString()))
    if (!submission.exists()) {
        error(
            "Could not find `${submission}`. Run polishing-and-annotation first: the " +
            "samples' gene coordinates come from its curated GFF3 output."
        )
    }
    return submission
}


workflow GENES_TREE {
    take:
    combined_fasta
    submission_dir

    main:
    treeRefMetadata = file(params.phylogenetic_analysis_tree_ref_metadata)
    if (!treeRefMetadata.exists()) {
        error("Tree reference metadata `${params.phylogenetic_analysis_tree_ref_metadata}` was not found.")
    }

    // 1. Reference gene coordinates, from the submitters' own annotation
    referenceAnnotations = FETCH_GENE_REFERENCE_ANNOTATIONS(
        treeRefMetadata,
        params.genes_tree_extraction_dir
    )

    // 2. Slice each gene out of every taxon
    extracted = EXTRACT_GENE_SEQUENCES(
        combined_fasta,
        submission_dir,
        referenceAnnotations.reference_genbank,
        params.genes_tree_genes,
        params.genes_tree_extraction_dir
    )

    // 3. One branch per gene. The in-frame copies exist for translation work and
    //    are not what the nucleotide trees are built from.
    geneFastas = extracted.gene_fastas
        .flatten()
        .filter { fasta -> !fasta.name.contains('.inframe.') }
        .filter { fasta -> fasta.size() > 0 }
        .map { fasta -> tuple(fasta.simpleName, fasta) }

    // 4. Align
    alignmentResult = RUN_GENE_MAFFT_ALIGNMENT(
        geneFastas,
        params.genes_tree_alignment_dir
    )

    // 5. Trim
    trimmingResult = RUN_GENE_TRIMAL_TRIMMING(
        alignmentResult.aligned_fasta,
        params.genes_tree_trimal_mode,
        params.genes_tree_trimming_dir
    )

    // 6. Infer
    treeResult = RUN_GENE_IQTREE_INFERENCE(
        trimmingResult.trimmed_fasta,
        treeRefMetadata,
        params.genes_tree_bootstrap_replicates,
        params.genes_tree_tree_dir
    )

    emit:
    gene_fastas = extracted.gene_fastas
    extraction_summary = extracted.summary_tsv
    aligned = alignmentResult.aligned_fasta
    trimmed = trimmingResult.trimmed_fasta
    trimming_stats = trimmingResult.trimming_stats
    tree_newick = treeResult.tree_newick
    tree_model_info = treeResult.model_info
    tree_stats = treeResult.tree_stats
}


workflow RUN_GENES_TREE {
    main:
    combinedFasta = resolveCombinedFasta()
    submissionDir = resolveSubmissionDir()
    log.info "Building per-gene trees (${params.genes_tree_genes}) from `${combinedFasta}`."
    GENES_TREE(Channel.of(combinedFasta), Channel.of(submissionDir))

    emit:
    gene_fastas        = GENES_TREE.out.gene_fastas
    extraction_summary = GENES_TREE.out.extraction_summary
    aligned            = GENES_TREE.out.aligned
    trimmed            = GENES_TREE.out.trimmed
    trimming_stats     = GENES_TREE.out.trimming_stats
    tree_newick        = GENES_TREE.out.tree_newick
    tree_model_info    = GENES_TREE.out.tree_model_info
    tree_stats         = GENES_TREE.out.tree_stats
}
