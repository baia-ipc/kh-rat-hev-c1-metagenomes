/*
 * Restore CDS reading frames in a consensus before GenBank submission.
 *
 * Method:
 * - locates each canonical gene in the consensus with miniprot
 * - codon-aware aligns its CDS to the reference CDS with MACSE, which flags
 *   frameshifts, and restores the frame by inserting N at each frameshift
 * - genes that already translate cleanly are left untouched
 *
 * Usage:
 *   Import `RESTORE_CDS_FRAMES` once per consensus, after the reference FASTA
 *   and reference GFF are available.
 *
 */
process RESTORE_CDS_FRAMES {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_submission'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_submission_dir}/${sample_id}.${assembler}", mode: 'copy', overwrite: true, pattern: "*.frame_changes.tsv"
    publishDir "${launchDir}/${params.polishing_and_annotation_results_assembly_dir}", mode: 'copy', overwrite: true, pattern: "*.corrected.fasta"

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)
    path(reference_fasta)
    path(reference_gff)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.corrected.fasta"),
          emit: corrected_fasta
    path("${sample_id}.${assembler}.frame_changes.tsv"), emit: changes

    script:
    """
    python3 ${projectDir}/../scripts/annotation/restore_cds_frames.py \\
      --reference-genome ${reference_fasta} \\
      --reference-gff ${reference_gff} \\
      --protected-genes ${params.polishing_and_annotation_canonical_genes.inspect()} \\
      --output-fasta ${sample_id}.${assembler}.corrected.fasta \\
      --changes-tsv ${sample_id}.${assembler}.frame_changes.tsv \\
      ${consensus_fasta}
    """
}
