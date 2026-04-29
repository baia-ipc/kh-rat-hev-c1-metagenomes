/*
 * Validate the host-depleted and trimmed reads required by taxonomy assembly.
 *
 * Method:
 * - checks that each sample has human-depleted read pairs
 * - checks that each sample has the corresponding trimmed read pairs
 * - emits a validated manifest for standalone execution
 *
 * Usage:
 *   Import `VALIDATE_TAXONOMY_ASSEMBLY_INPUTS` before standalone taxonomy
 *   assembly workflows that reconstruct their inputs from the run workspace.
 *
 */
process VALIDATE_TAXONOMY_ASSEMBLY_INPUTS {
    label 'taxonomy_assembly_light'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true

    input:
    path(samples_tsv)

    output:
    path("validated_taxonomy_assembly_samples.tsv"), emit: validated_manifest

    script:
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/validate_taxonomy_assembly_inputs.py \\
      ${samples_tsv.inspect()} \\
      ${launchDir.inspect()} \\
      ${params.taxonomy_assembly_clean_reads_dir.inspect()} \\
      ${params.input_qc_trimmed_dir.inspect()} \\
      --output-tsv "validated_taxonomy_assembly_samples.tsv"
    """
}
