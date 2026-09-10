/*
 * Extract per-gene nucleotide sequences for every taxon in the phylogeny.
 *
 * Method:
 * - takes sample gene coordinates from the curated GFF3 written by
 *   polishing-and-annotation, and reference coordinates from the GenBank records
 * - slices both out of the same combined FASTA the genome tree was built from,
 *   so the gene trees carry identical taxon names
 * - leaves a reference out of a gene's FASTA when its record does not annotate
 *   that gene, rather than inferring coordinates for it
 *
 * Usage:
 *   Import `EXTRACT_GENE_SEQUENCES` once per run.
 *
 */
process EXTRACT_GENE_SEQUENCES {
    label 'genes_tree_light'
    conda "${projectDir}/../${params.genes_tree_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true

    input:
    path(combined_fasta)
    path(submission_dir)
    path(reference_genbank)
    val(genes)
    val(output_dir)

    output:
    path('*.fasta'), emit: gene_fastas
    path('gene_extraction_summary.tsv'), emit: summary_tsv

    script:
    """
    python3 ${projectDir}/../scripts/genes_tree/extract_gene_sequences.py \\
        --genes ${genes} \\
        --output-dir . \\
        --summary gene_extraction_summary.tsv \\
        ${combined_fasta} \\
        ${submission_dir} \\
        ${reference_genbank}
    """
}
