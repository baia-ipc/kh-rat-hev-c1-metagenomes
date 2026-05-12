/*
 * Create the tree refdata inventory table from validation records.
 *
 * Method:
 * - collects validation records from upstream modules
 * - emits one TSV inventory covering all validated tree references in the run
 *
 * Usage:
 *   Import `EMIT_TREE_REFDATA_INVENTORY` into a workflow that provides the
 *   validation records to summarize.
 *
 */
process EMIT_TREE_REFDATA_INVENTORY {
    label 'tree_refdata_inventory'
    conda "${projectDir}/../${params.input_qc_env}"
    publishDir "${launchDir}/${params.tree_refdata_prep_inventory_dir}", mode: 'copy', overwrite: true

    input:
    path(validation_records)

    output:
    path('refdata_inventory.tsv'), emit: inventory_tsv

    script:
    def recordArgs = validation_records.collect { it.toString().inspect() }.join(' ')
    """
    python3 ${projectDir}/../scripts/refdata_preparation/emit_refdata_inventory.py \\
      ${recordArgs} \\
      --output-tsv refdata_inventory.tsv
    """
}
