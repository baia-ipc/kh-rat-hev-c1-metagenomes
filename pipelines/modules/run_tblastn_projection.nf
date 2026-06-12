/*
 * Run tblastn of reference proteins against each consensus and summarise the hits.
 *
 * Method:
 * - aligns each HEV-C1 reference protein against the consensus contigs (no DB build, `-subject`)
 * - merges per-feature HSP intervals, computes subject coverage and best identity
 * - emits a per-(sample, gene) presence call (full/partial/absent)
 *
 * Usage:
 *   Import `RUN_TBLASTN_PROJECTION` after `EXTRACT_REFERENCE_PROTEINS` once per consensus.
 *
 */
process RUN_TBLASTN_PROJECTION {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_tblastn_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)
    path(reference_proteins)
    path(reference_features_tsv)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.tblastn.tsv"),
          path("${sample_id}.${assembler}.tblastn.summary.tsv"),
          emit: tblastn_result
    path("${sample_id}.${assembler}.tblastn.summary.tsv"), emit: summary

    script:
    """
    set -euo pipefail

    tblastn \\
      -query ${reference_proteins} \\
      -subject ${consensus_fasta} \\
      -evalue ${params.polishing_and_annotation_tblastn_e_value} \\
      -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \\
      > ${sample_id}.${assembler}.tblastn.tsv

    python3 ${projectDir}/../scripts/annotation/parse_tblastn_hits.py \\
      --sample ${sample_id.inspect()} \\
      --assembler ${assembler.inspect()} \\
      --hits ${sample_id}.${assembler}.tblastn.tsv \\
      --reference-features ${reference_features_tsv} \\
      --summary-tsv ${sample_id}.${assembler}.tblastn.summary.tsv \\
      --full-subject-cov ${params.polishing_and_annotation_tblastn_full_subject_cov} \\
      --full-identity ${params.polishing_and_annotation_tblastn_full_identity} \\
      --partial-subject-cov ${params.polishing_and_annotation_tblastn_partial_subject_cov} \\
      --partial-identity ${params.polishing_and_annotation_tblastn_partial_identity}
    """
}
