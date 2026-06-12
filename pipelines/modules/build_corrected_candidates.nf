/*
 * Repoint the selected-candidates table at the frame-restored consensuses.
 *
 * Method:
 * - rewrites the `Consensus FASTA` column of `selected_candidates.tsv` to the
 *   per-sample corrected FASTA, so downstream phylogenetics runs on the final
 *   (frame-restored) sequences while keeping every quality metric column
 * - the corrected FASTAs are staged as inputs purely to order this step after
 *   frame restoration has published them
 *
 * Usage:
 *   Import `BUILD_CORRECTED_CANDIDATES` after `RESTORE_CDS_FRAMES`.
 *
 */
process BUILD_CORRECTED_CANDIDATES {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_submission_dir}", mode: 'copy', overwrite: true, pattern: "*.tsv"

    input:
    path(selected_candidates_tsv)
    path(corrected_fastas)

    output:
    path("corrected_selected_candidates.tsv"), emit: tsv

    script:
    """
    python3 ${projectDir}/../scripts/annotation/build_corrected_candidates.py \\
      ${selected_candidates_tsv} \\
      --consensus-dir ${params.polishing_and_annotation_results_assembly_dir.inspect()} \\
      --output corrected_selected_candidates.tsv
    """
}
