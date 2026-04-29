/*
 * Validate the trimmed-read inputs required for host depletion.
 *
 * Method:
 * - checks the sample manifest for unique sample identifiers
 * - verifies the trimmed FASTQs and fastp JSON files expected from input-QC
 * - emits a validated manifest for standalone host depletion
 *
 * Usage:
 *   Import `VALIDATE_HOST_DEPLETION_INPUTS` before any standalone
 *   host-depletion execution.
 *
 */
process VALIDATE_HOST_DEPLETION_INPUTS {
    label 'host_depletion_light'
    conda "/home/baia/prj/hev-c1/code-test/${params.host_depletion_env}"
    publishDir "${launchDir}/${params.host_depletion_metrics_dir}", mode: 'copy', overwrite: true, pattern: "validated_host_depletion_samples.tsv"

    input:
    path(samples_manifest)

    output:
    path("validated_host_depletion_samples.tsv"), emit: validated_manifest

    script:
    """
    python3 ${projectDir}/../scripts/host_depletion/validate_host_depletion_inputs.py \\
      ${samples_manifest.inspect()} \\
      ${launchDir.inspect()} \\
      ${params.input_qc_trimmed_dir.inspect()} \\
      ${params.input_qc_metrics_dir.inspect()} \\
      --output-tsv "validated_host_depletion_samples.tsv"
    """
}
