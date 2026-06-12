/*
 * Curate CDS annotations on a frame-restored consensus for NCBI submission.
 *
 * Method:
 * - projects the reference proteins onto the corrected consensus with miniprot
 * - writes a submission GFF3 with the correct codon_start (from the CDS phase)
 *   and 5'/3'-partial flags
 * - always keeps the canonical genes (ORF1/ORF2/ORF3); keeps accessory ORFs
 *   only when they start with Met (or are legitimately 5'-partial), have no
 *   internal stops, and retain amino-acid similarity to the reference
 *
 * Usage:
 *   Import `CURATE_CDS_ANNOTATIONS` once per corrected consensus.
 *
 */
process CURATE_CDS_ANNOTATIONS {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_submission_dir}/${sample_id}.${assembler}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(corrected_fasta)
    path(reference_proteins)
    path(reference_features)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.curated.gff"),
          emit: curated_gff
    path("${sample_id}.${assembler}.curation.tsv"), emit: curation

    script:
    """
    python3 ${projectDir}/../scripts/annotation/curate_cds_annotations.py \\
      --reference-proteins ${reference_proteins} \\
      --reference-features ${reference_features} \\
      --canonical-genes ${params.polishing_and_annotation_canonical_genes.inspect()} \\
      --min-accessory-identity ${params.polishing_and_annotation_min_accessory_identity} \\
      --output-gff ${sample_id}.${assembler}.curated.gff \\
      --curation-tsv ${sample_id}.${assembler}.curation.tsv \\
      ${corrected_fasta}
    """
}
