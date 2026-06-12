/*
 * Annotate one consensus FASTA with Prokka.
 *
 * Method:
 * - runs Prokka in viral mode with the HEV-C1 protein set passed via `--proteins`
 *   so reference gene labels are transferred onto matching CDS
 * - publishes the full per-sample Prokka output directory into the run
 *
 * Usage:
 *   Import `RUN_PROKKA` after `EXTRACT_REFERENCE_PROTEINS` has produced the
 *   HEV-C1 protein FASTA.
 *
 */
process RUN_PROKKA {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_prokka'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_prokka_dir}", mode: 'copy', overwrite: true, pattern: "${sample_id}.${assembler}/**"

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)
    path(reference_proteins)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}/${sample_id}.${assembler}.gff"),
          path("${sample_id}.${assembler}/${sample_id}.${assembler}.gbk"),
          path("${sample_id}.${assembler}/${sample_id}.${assembler}.faa"),
          path("${sample_id}.${assembler}/${sample_id}.${assembler}.txt"),
          emit: prokka_result
    path("${sample_id}.${assembler}/${sample_id}.${assembler}.gff"), emit: gff
    path("${sample_id}.${assembler}/${sample_id}.${assembler}.txt"), emit: stats_txt

    script:
    """
    prokka \\
      --outdir ${sample_id}.${assembler} \\
      --prefix ${sample_id}.${assembler} \\
      --kingdom ${params.polishing_and_annotation_prokka_kingdom} \\
      --genus ${params.polishing_and_annotation_prokka_genus} \\
      --species ${params.polishing_and_annotation_prokka_species} \\
      --proteins ${reference_proteins} \\
      --mincontiglen ${params.polishing_and_annotation_prokka_mincontiglen} \\
      --cpus ${task.cpus} \\
      --force \\
      --quiet \\
      ${params.polishing_and_annotation_prokka_extra_args} \\
      ${consensus_fasta}
    """
}
