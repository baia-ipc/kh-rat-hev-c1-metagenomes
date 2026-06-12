/*
 * Build the BioSample + SRA metadata tables for an SRA submission of the reads.
 *
 * Method:
 * - reads the sample metadata table and writes a BioSample attributes table and
 *   an SRA library/run table (one row per input sample) with the paired FASTQ
 *   filenames; all input samples are included
 *
 * Usage:
 *   Import `BUILD_SRA_METADATA` in the submission part of the workflow.
 *
 */
process BUILD_SRA_METADATA {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_results_sra_dir}", mode: 'copy', overwrite: true

    input:
    path(metadata)

    output:
    path("biosample_attributes.tsv"), emit: biosample
    path("sra_metadata.tsv"), emit: sra

    script:
    """
    python3 ${projectDir}/../scripts/annotation/build_sra_metadata.py \\
      --metadata ${metadata} \\
      --output-biosample biosample_attributes.tsv \\
      --output-sra sra_metadata.tsv
    """
}
