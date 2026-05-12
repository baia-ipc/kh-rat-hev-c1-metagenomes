/*
 * Run MAFFT alignment with L-INS-i algorithm.
 *
 * Method:
 * - aligns sequences using mafft L-INS-i algorithm (slow but accurate)
 * - suitable for divergent sequences like HEV genotypes
 * - emits aligned FASTA file
 *
 * Usage:
 *   Import `RUN_MAFFT_ALIGNMENT` to align phylogenetic sequences.
 *
 */
process RUN_MAFFT_ALIGNMENT {
    label 'phylogenetic_alignment'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_alignment_dir}", mode: 'copy', overwrite: true

    input:
    path(combined_fasta)

    output:
    path('mafft_aligned.fasta'), emit: aligned_fasta

    script:
    """
    mafft --localpair --maxiterate 1000 \\
        --thread ${task.cpus} \\
        ${combined_fasta} > mafft_aligned.fasta
    """
}
