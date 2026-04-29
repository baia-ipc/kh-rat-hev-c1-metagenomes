/*
 * Validate a downloaded reference asset.
 *
 * Method:
 * - reads a JSON metadata record emitted by a download module
 * - checks that the referenced file exists in the refdata tree
 * - applies reference-type-specific validation rules
 * - emits a validated provenance record
 *
 * Usage:
 *   Import `VALIDATE_REFERENCE_ASSET` after one or more reference download
 *   modules.
 *
 */
process VALIDATE_REFERENCE_ASSET {
    tag { "${meta.reference_id}:${meta.accession}" }
    label 'refdata_validation'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.refdata_prep_validation_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(download_meta_json)

    output:
    path("${meta.reference_id}__${meta.accession}.validation.json")

    script:
    """
    python3 ${projectDir}/../scripts/refdata_preparation/validate_reference.py \\
      ${download_meta_json.inspect()} \\
      ${launchDir.inspect()} \\
      --record-json ${"${meta.reference_id}__${meta.accession}.validation.json".inspect()}
    """
}
