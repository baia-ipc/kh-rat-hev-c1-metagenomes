/*
 * Align one gene's sequences with mafft.
 *
 * Method:
 * - aligns with the L-INS-i algorithm (--localpair --maxiterate 1000), the same
 *   settings the whole-genome phylogeny uses, so gene and genome trees differ
 *   only in the data they are given
 *
 * Usage:
 *   Import `RUN_GENE_MAFFT_ALIGNMENT` and feed it a (gene, fasta) channel.
 *
 */
process RUN_GENE_MAFFT_ALIGNMENT {
    tag "${gene}"
    label 'genes_tree_alignment'
    conda "${projectDir}/../${params.genes_tree_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(gene), path(gene_fasta)
    val(output_dir)

    output:
    tuple val(gene), path("${gene}.aligned.fasta"), emit: aligned_fasta

    script:
    """
    mafft --localpair --maxiterate 1000 \\
        --thread ${task.cpus} \\
        ${gene_fasta} > ${gene}.aligned.fasta
    """
}
