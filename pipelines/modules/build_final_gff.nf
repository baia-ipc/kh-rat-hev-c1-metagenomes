/*
 * Build the final per-sample annotation GFF (Liftoff + tBLASTn rescue).
 *
 * Method:
 * - starts from the Liftoff-transferred GFF (collinear synteny-aware lift)
 * - appends genes that tBLASTn found above coverage/identity thresholds but
 *   Liftoff missed; each rescued feature carries `source_evidence=tblastn`
 * - injects the reference `note=ORFx` attribute on every CDS so downstream
 *   tools and viewers see both the locus_tag and the conventional ORF label
 * - publishes the GFF into both the run's outs/ and the user-facing results/
 *
 * Usage:
 *   Import `BUILD_FINAL_GFF` once per consensus, after Liftoff and tBLASTn.
 *
 */
process BUILD_FINAL_GFF {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_liftoff_dir}/${sample_id}.${assembler}", mode: 'copy', overwrite: true, pattern: "${sample_id}.${assembler}.final.gff"
    publishDir "${launchDir}/${params.polishing_and_annotation_results_gff_dir}", mode: 'copy', overwrite: true, pattern: "${sample_id}.${assembler}.final.gff"

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta),
          path(liftoff_gff), path(liftoff_summary),
          path(tblastn_hits), path(tblastn_summary)
    path(reference_features_tsv)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.final.gff"),
          emit: final_gff_tuple
    path("${sample_id}.${assembler}.final.gff"), emit: final_gff

    script:
    """
    python3 ${projectDir}/../scripts/annotation/build_final_gff.py \\
      --sample ${sample_id.inspect()} \\
      --assembler ${assembler.inspect()} \\
      --liftoff-gff ${liftoff_gff} \\
      --liftoff-summary ${liftoff_summary} \\
      --tblastn-hits ${tblastn_hits} \\
      --tblastn-summary ${tblastn_summary} \\
      --reference-features ${reference_features_tsv} \\
      --consensus-fasta ${consensus_fasta} \\
      --output-gff ${sample_id}.${assembler}.final.gff
    """
}
