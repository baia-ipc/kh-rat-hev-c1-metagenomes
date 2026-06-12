/*
 * Convert the HEV-C1 reference GenBank into a GFF3 file for Liftoff.
 *
 * Method:
 * - parses the GenBank record with BioPython
 * - emits one parent gene + child CDS pair per reference CDS
 * - publishes the GFF alongside the proteins/features TSV in the reference cache
 *
 * Usage:
 *   Import `EXTRACT_REFERENCE_GFF` after `FETCH_HEV_C1_GENBANK`.
 *
 */
process EXTRACT_REFERENCE_GFF {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_refcache_dir}", mode: 'copy', overwrite: true

    input:
    path(reference_gb)

    output:
    path('hev_c1_reference.gff3'), emit: gff

    script:
    """
    python3 ${projectDir}/../scripts/annotation/extract_reference_gff.py \\
      ${reference_gb.inspect()} \\
      --gff hev_c1_reference.gff3
    """
}
