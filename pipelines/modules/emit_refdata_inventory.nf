/*
 * Create the refdata inventory table from validation records.
 *
 * Method:
 * - collects validation records from upstream modules
 * - emits one TSV inventory covering all validated references in the run
 *
 * Usage:
 *   Import `EMIT_REFDATA_INVENTORY` into a workflow that provides the
 *   validation records to summarize.
 *
 */
process EMIT_REFDATA_INVENTORY {
    label 'refdata_inventory'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.refdata_prep_inventory_dir}", mode: 'copy', overwrite: true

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
