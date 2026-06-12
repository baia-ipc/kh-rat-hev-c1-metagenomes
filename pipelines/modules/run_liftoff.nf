/*
 * Transfer the HEV-C1 reference annotation onto each consensus with Liftoff.
 *
 * Method:
 * - aligns the reference FASTA to the consensus FASTA with minimap2 (internal to Liftoff)
 * - lifts the reference GFF features onto consensus coordinates, respecting overlapping ORFs
 * - emits the lifted GFF, the unmapped-feature list, and a flat per-feature summary
 *
 * Usage:
 *   Import `RUN_LIFTOFF` after `EXTRACT_REFERENCE_GFF` and once per consensus.
 *
 */
process RUN_LIFTOFF {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_prokka'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_liftoff_dir}/${sample_id}.${assembler}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)
    path(reference_fasta)
    path(reference_gff)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.liftoff.gff"),
          path("${sample_id}.${assembler}.liftoff.unmapped.txt"),
          path("${sample_id}.${assembler}.liftoff.summary.tsv"),
          emit: liftoff_result
    path("${sample_id}.${assembler}.liftoff.summary.tsv"), emit: summary
    path("${sample_id}.${assembler}.liftoff.gff"), emit: gff

    script:
    """
    set -euo pipefail

    liftoff \\
      -g ${reference_gff} \\
      -o ${sample_id}.${assembler}.liftoff.gff \\
      -u ${sample_id}.${assembler}.liftoff.unmapped.txt \\
      -dir liftoff_intermediate \\
      -copies \\
      -polish \\
      -a ${params.polishing_and_annotation_liftoff_coverage} \\
      -s ${params.polishing_and_annotation_liftoff_identity} \\
      -p ${task.cpus} \\
      ${consensus_fasta} \\
      ${reference_fasta}

    python3 ${projectDir}/../scripts/annotation/summarise_liftoff.py \\
      --sample ${sample_id.inspect()} \\
      --assembler ${assembler.inspect()} \\
      --liftoff-gff ${sample_id}.${assembler}.liftoff.gff \\
      --unmapped ${sample_id}.${assembler}.liftoff.unmapped.txt \\
      --summary-tsv ${sample_id}.${assembler}.liftoff.summary.tsv \\
      --full-coverage ${params.polishing_and_annotation_liftoff_full_coverage} \\
      --full-identity ${params.polishing_and_annotation_liftoff_full_identity}

    rm -rf liftoff_intermediate
    """
}
