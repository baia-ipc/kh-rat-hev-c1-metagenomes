/*
 * Validate a downloaded tree reference asset without genotype-specific constraints.
 *
 * Method:
 * - reads a JSON metadata record emitted by a download module
 * - checks that the referenced file exists in the refdata tree
 * - validates FASTA format and accession consistency (no genotype-specific length checks)
 * - emits a validated provenance record
 *
 * Usage:
 *   Import `VALIDATE_TREE_REFERENCE_ASSET` after tree reference download modules.
 *
 */
process VALIDATE_TREE_REFERENCE_ASSET {
    tag { "${meta.reference_id}:${meta.accession}" }
    label 'tree_refdata_validation'
    conda "${projectDir}/../${params.input_qc_env}"
    publishDir "${launchDir}/${params.tree_refdata_prep_validation_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(download_meta_json)

    output:
    path("${meta.reference_id}__${meta.accession}.validation.json")

    script:
    """
    python3 ${projectDir}/../scripts/refdata_preparation/validate_tree_reference.py \\
      ${download_meta_json.inspect()} \\
      ${launchDir.inspect()} \\
      --record-json ${"${meta.reference_id}__${meta.accession}.validation.json".inspect()}
    """
}
