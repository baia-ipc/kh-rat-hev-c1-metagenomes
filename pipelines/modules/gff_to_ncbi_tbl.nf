/*
 * Convert a curated submission GFF3 into an NCBI 5-column feature table.
 *
 * Method:
 * - emits one `>Feature` block per sequence with gene/CDS features
 * - carries codon_start (from GFF phase) and `<`/`>` partial markers so 5'/3'
 *   truncated CDS are submitted in the correct reading frame
 *
 * Usage:
 *   Import `GFF_TO_NCBI_TBL` once per curated GFF, as the final submission step.
 *
 */
process GFF_TO_NCBI_TBL {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_submission_dir}/${sample_id}.${assembler}", mode: 'copy', overwrite: true, pattern: "*.tbl"

    input:
    tuple val(sample_id), val(assembler), path(curated_gff)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.tbl"),
          emit: tbl

    script:
    """
    python3 ${projectDir}/../scripts/annotation/gff_to_ncbi_tbl.py \\
      ${curated_gff} \\
      --transl-table ${params.polishing_and_annotation_transl_table} \\
      --include-gene-features \\
      -o ${sample_id}.${assembler}.tbl
    """
}
