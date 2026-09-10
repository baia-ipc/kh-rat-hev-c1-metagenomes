/*
 * Fetch the GenBank records for the tree reference accessions.
 *
 * Method:
 * - downloads every tree reference accession in one NCBI efetch request
 * - reuses a cached record set when one is already staged in the run directory
 *
 * The submitters' annotation is used rather than a protein projection because
 * ORF3 is too short and too divergent to be detected by homology in the C3/C4
 * references, which are the outgroups the trees are rooted on.
 *
 * Usage:
 *   Import `FETCH_GENE_REFERENCE_ANNOTATIONS` once per run.
 *
 */
process FETCH_GENE_REFERENCE_ANNOTATIONS {
    label 'genes_tree_light'
    conda "${projectDir}/../${params.genes_tree_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true

    input:
    path(accessions_tsv)
    val(output_dir)

    output:
    path('reference_records.gb'), emit: reference_genbank

    script:
    """
    python3 ${projectDir}/../scripts/genes_tree/fetch_reference_annotations.py \\
        ${accessions_tsv} \\
        reference_records.gb
    """
}
