/*
 * Combine filtered consensus and tree reference sequences.
 *
 * Method:
 * - concatenates filtered consensus FASTA with all tree reference FASTA files
 * - emits single combined FASTA for alignment
 *
 * Usage:
 *   Import `COMBINE_SEQUENCES_FOR_ALIGNMENT` to merge consensus and references.
 *
 */
process COMBINE_SEQUENCES_FOR_ALIGNMENT {
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_combine_dir}", mode: 'copy', overwrite: true

    input:
    path(consensus_fasta)
    path(reference_dir)

    output:
    path('combined_sequences.fasta'), emit: combined_fasta

    script:
    """
    # Start with consensus sequences
    cat ${consensus_fasta} > combined_sequences.fasta

    # Append all tree reference sequences
    for ref_file in ${reference_dir}/*.fasta; do
        cat "\$ref_file" >> combined_sequences.fasta
    done
    """
}
