/*
 * Bundle the final sequences and feature tables for NCBI submission.
 *
 * Method:
 * - concatenates the frame-restored consensus FASTAs into one multi-FASTA (.fsa)
 *   and the per-sample feature tables into one .tbl, with clean matching SeqIDs
 *   (the sample id) so they pair in table2asn
 *
 * Usage:
 *   Import `BUNDLE_SUBMISSION` after frame restoration and feature-table steps.
 *
 */
process BUNDLE_SUBMISSION {
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_results_genbank_dir}", mode: 'copy', overwrite: true

    input:
    path(corrected_fastas)
    path(tbls)
    path(depth_tsvs)
    path(metadata)

    output:
    path("all_consensus.fsa"), emit: fasta
    path("all_consensus.tbl"), emit: tbl
    path("source_modifiers.tsv"), emit: src

    script:
    """
    python3 ${projectDir}/../scripts/annotation/bundle_submission.py \\
      --input-dir . \\
      --min-depth ${params.polishing_and_annotation_submission_min_depth} \\
      --min-breadth ${params.polishing_and_annotation_submission_min_breadth} \\
      --metadata ${metadata} \\
      --output-fasta all_consensus.fsa \\
      --output-tbl all_consensus.tbl \\
      --output-src source_modifiers.tsv
    """
}
