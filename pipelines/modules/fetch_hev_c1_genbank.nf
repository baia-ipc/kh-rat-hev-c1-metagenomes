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
    tag { "${params.annotation_reference_accession}" }
    label 'annotation_download'
    conda "${projectDir}/../${params.annotation_env}"
    publishDir "${launchDir}/${params.annotation_refcache_dir}", mode: 'copy', overwrite: true

    output:
    path("${params.annotation_reference_accession}.gb"), emit: genbank

    script:
    def cached = "${launchDir}/${params.annotation_reference_genbank}"
    def forceFlag = params.annotation_force_refdownload ? '--force' : ''
    """
    python3 ${projectDir}/../scripts/annotation/fetch_reference_genbank.py \\
      ${params.annotation_reference_accession.inspect()} \\
      ${cached.inspect()} \\
      ${"${params.annotation_reference_accession}.gb".inspect()} \\
      ${forceFlag}
    """
}
