/*
 * Compute the real-base pairwise identity matrix and its ranked copy.
 *
 * Method:
 * - compares each pair only over columns where both have A/C/G/T, so gaps and
 *   ambiguous bases are excluded pairwise rather than counted as differences
 * - writes the matrix in alignment order, the compared-site counts, a ranked
 *   copy (samples in tree order, references by mean identity to the samples)
 *   and a per-reference summary
 *
 * Usage:
 *   Import `COMPUTE_PAIRWISE_IDENTITY` once per run.
 *
 */
process COMPUTE_PAIRWISE_IDENTITY {
    label 'pairwise_identity_light'
    conda "${projectDir}/../${params.pairwise_identity_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${results_dir}", mode: 'copy', overwrite: true, pattern: '*_ranked*.tsv'

    input:
    path(subset_fasta)
    path(tree_newick)
    path(tree_ref_metadata, stageAs: 'tree_ref_metadata.tsv')
    val(output_dir)
    val(results_dir)

    output:
    path('pairwise_identity_realbases.tsv'), emit: matrix
    path('pairwise_identity_realbases_shared_sites.tsv'), emit: shared_sites
    path('pairwise_identity_realbases_ranked.tsv'), emit: ranked
    path('pairwise_identity_realbases_ranked_summary.tsv'), emit: ranked_summary

    script:
    """
    python3 ${projectDir}/../scripts/pairwise_identity/pairwise_identity_realbases.py \\
        --prefix pairwise_identity \\
        ${subset_fasta} \\
        ${tree_newick} \\
        ${tree_ref_metadata}
    """
}
