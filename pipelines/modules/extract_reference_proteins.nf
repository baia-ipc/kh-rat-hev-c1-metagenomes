/*
 * Extract HEV-C1 reference proteins and feature metadata.
 *
 * Method:
 * - parses the reference GenBank record with BioPython
 * - emits a protein FASTA whose headers encode the gene name (token 1) and
 *   product (rest), so Prokka's `--proteins` flag transfers the labels onto
 *   matching CDS in each consensus
 * - emits a feature TSV that defines the columns of the per-sample presence
 *   matrix
 *
 * Usage:
 *   Import `EXTRACT_REFERENCE_PROTEINS` after `FETCH_HEV_C1_GENBANK`.
 *
 */
process EXTRACT_REFERENCE_PROTEINS {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_refcache_dir}", mode: 'copy', overwrite: true

    input:
    path(reference_gb)

    output:
    path('hev_c1_reference.proteins.faa'), emit: proteins_faa
    path('hev_c1_reference.features.tsv'), emit: features_tsv

    script:
    """
    python3 ${projectDir}/../scripts/annotation/extract_reference_proteins.py \\
      ${reference_gb.inspect()} \\
      --proteins-faa hev_c1_reference.proteins.faa \\
      --features-tsv hev_c1_reference.features.tsv
    """
}
