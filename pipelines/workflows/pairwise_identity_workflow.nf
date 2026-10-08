/*
 * Pairwise nucleotide identity among the HEV-C1 genomes of the phylogeny.
 *
 * Method:
 * - takes the alignment and tree published by phylogenetic-analysis
 * - keeps the samples and the HEV-C1 references, dropping the outgroup genotypes
 * - computes real-base pairwise identity and a copy ranked against the tree
 *
 * Usage:
 *   Import `PAIRWISE_IDENTITY` into entrypoints, or `RUN_PAIRWISE_IDENTITY` to
 *   resolve the inputs from the run directory.
 *
 */
nextflow.enable.dsl = 2

include { SUBSET_ALIGNMENT_BY_GENOTYPE } from '../modules/subset_alignment_by_genotype'
include { COMPUTE_PAIRWISE_IDENTITY } from '../modules/compute_pairwise_identity'


def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}


def resolvePublishedPhylogenyFile(relativePath) {
    def published = file(runtimeRelativePath(relativePath))
    if (!published.exists()) {
        error(
            "Could not find `${published}`. Run phylogenetic-analysis first: pairwise " +
            "identity is computed from its alignment and ordered by its tree."
        )
    }
    return published
}


def resolveSampleMetadata() {
    // An explicit setting wins; otherwise use the run's sample manifest when the
    // run has one. Without either, the samples keep their plain IDs.
    def configured = params.pairwise_identity_sample_metadata ?:
        (params.containsKey('input_qc_manifest') ? params.input_qc_manifest : '')
    if (!configured) {
        log.info "No sample metadata configured; samples keep their plain IDs."
        return []
    }
    def metadata = file(runtimeRelativePath(configured))
    if (!metadata.exists()) {
        log.warn "Sample metadata `${metadata}` was not found; samples keep their plain IDs."
        return []
    }
    return metadata
}


workflow PAIRWISE_IDENTITY {
    take:
    aligned_fasta
    tree_newick
    sample_metadata

    main:
    treeRefMetadata = file(params.phylogenetic_analysis_tree_ref_metadata)
    if (!treeRefMetadata.exists()) {
        error("Tree reference metadata `${params.phylogenetic_analysis_tree_ref_metadata}` was not found.")
    }

    // 1. Samples + chosen reference genotypes, all-gap columns removed
    subset = SUBSET_ALIGNMENT_BY_GENOTYPE(
        aligned_fasta,
        treeRefMetadata,
        sample_metadata,
        params.pairwise_identity_genotypes,
        params.pairwise_identity_subset_dir
    )

    // 2. Real-base identity matrix and ranked copy
    identity = COMPUTE_PAIRWISE_IDENTITY(
        subset.subset_fasta,
        tree_newick,
        treeRefMetadata,
        params.pairwise_identity_identity_dir,
        params.pairwise_identity_results_dir
    )

    emit:
    subset_fasta   = subset.subset_fasta
    matrix         = identity.matrix
    shared_sites   = identity.shared_sites
    ranked         = identity.ranked
    ranked_summary = identity.ranked_summary
}


workflow RUN_PAIRWISE_IDENTITY {
    main:
    alignedFasta = resolvePublishedPhylogenyFile("${params.phylogenetic_analysis_alignment_dir}/mafft_aligned.fasta")
    treeNewick = resolvePublishedPhylogenyFile("${params.phylogenetic_analysis_results_tree_dir}/tree.treefile")
    sampleMetadata = resolveSampleMetadata()
    log.info "Computing pairwise identity (${params.pairwise_identity_genotypes} references) from `${alignedFasta}`."
    PAIRWISE_IDENTITY(Channel.of(alignedFasta), Channel.of(treeNewick), sampleMetadata)

    emit:
    subset_fasta   = PAIRWISE_IDENTITY.out.subset_fasta
    matrix         = PAIRWISE_IDENTITY.out.matrix
    shared_sites   = PAIRWISE_IDENTITY.out.shared_sites
    ranked         = PAIRWISE_IDENTITY.out.ranked
    ranked_summary = PAIRWISE_IDENTITY.out.ranked_summary
}
