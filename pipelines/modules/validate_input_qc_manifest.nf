/*
 * Validate the input-QC sample manifest and input mate pairs.
 *
 * Method:
 * - checks required manifest columns
 * - verifies unique sample identifiers
 * - confirms that both mate files exist and are readable
 *
 * Usage:
 *   Import `VALIDATE_INPUT_QC_MANIFEST` before launching any read-level QC or
 *   preprocessing tasks.
 *
 */
process VALIDATE_INPUT_QC_MANIFEST {
    label 'input_qc_light'
    conda "/home/baia/prj/hev-c1/code-test/${params.input_qc_env}"
    publishDir "${launchDir}/${params.input_qc_metrics_dir}", mode: 'copy', overwrite: true, pattern: "validated_samples.tsv"

    input:
    path(samples_manifest)

    output:
    path("validated_samples.tsv"), emit: validated_manifest

    script:
    """
    python3 ${projectDir}/../scripts/input_qc/validate_input_qc_manifest.py \\
      ${samples_manifest.inspect()} \\
      ${launchDir.inspect()} \\
      --output-tsv "validated_samples.tsv"
    """
}
