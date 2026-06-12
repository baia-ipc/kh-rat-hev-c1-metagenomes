/*
 * Fetch the HEV-C1 reference annotation in GenBank format.
 *
 * Method:
 * - reuses a cached `refdata/hev_c1_reference/<accession>.gb` if available
 * - otherwise downloads the record from NCBI EUtils (rettype=gb) and caches it
 * - publishes the GenBank file into the run's annotation reference-cache dir
 *
 * Usage:
 *   Import `FETCH_HEV_C1_GENBANK` into the annotation workflow before the
 *   reference proteins are extracted for Prokka.
 *
 */
process FETCH_HEV_C1_GENBANK {
    tag { "${params.polishing_and_annotation_reference_accession}" }
    label 'polishing_and_annotation_download'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_refcache_dir}", mode: 'copy', overwrite: true

    output:
    path("${params.polishing_and_annotation_reference_accession}.gb"), emit: genbank

    script:
    def cached = "${launchDir}/${params.polishing_and_annotation_reference_genbank}"
    def forceFlag = params.polishing_and_annotation_force_refdownload ? '--force' : ''
    """
    python3 ${projectDir}/../scripts/annotation/fetch_reference_genbank.py \\
      ${params.polishing_and_annotation_reference_accession.inspect()} \\
      ${cached.inspect()} \\
      ${"${params.polishing_and_annotation_reference_accession}.gb".inspect()} \\
      ${forceFlag}
    """
}
