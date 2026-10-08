/*
 * Subset the phylogeny alignment to the samples and the chosen reference genotypes.
 *
 * Method:
 * - keeps every sample plus the references whose genotype is listed
 * - drops the columns left as gaps in every kept sequence
 * - labels samples `<sample>/<country>/<host>/<year>` from the sample metadata,
 *   or keeps their plain IDs when no metadata is given
 *
 * Usage:
 *   Import `SUBSET_ALIGNMENT_BY_GENOTYPE` once per run. Pass `[]` as
 *   `sample_metadata` to keep the plain sample IDs.
 *
 */
process SUBSET_ALIGNMENT_BY_GENOTYPE {
    label 'pairwise_identity_light'
    conda "${projectDir}/../${params.pairwise_identity_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true

    input:
    path(aligned_fasta)
    path(tree_ref_metadata, stageAs: 'tree_ref_metadata.tsv')
    path(sample_metadata, stageAs: 'sample_metadata.tsv')
    val(genotypes)
    val(output_dir)

    output:
    path('hev_c1_aligned.fasta'), emit: subset_fasta

    script:
    def metadataArg = sample_metadata ? "--sample-metadata ${sample_metadata}" : ''
    """
    python3 ${projectDir}/../scripts/pairwise_identity/subset_alignment.py \\
        --genotypes ${genotypes} \\
        ${metadataArg} \\
        ${aligned_fasta} \\
        ${tree_ref_metadata} \\
        hev_c1_aligned.fasta
    """
}
