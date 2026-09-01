/*
 * Call ORF-level nucleotide substitutions and indels for one sample against
 * the HEV-C1 reference genome.
 *
 * Method:
 * - global-aligns the sample's submitted consensus to the reference genome
 * - walks the alignment within ORF1/ORF2/ORF3 to call substitutions
 *   (codon-aware, amino-acid consequence classified) and indels (flagged
 *   when large or built from placeholder N bases)
 *
 * Usage:
 *   Import `CALL_ORF_VARIANTS` once per (sample, assembler) consensus.
 *
 */
process CALL_ORF_VARIANTS {
    tag { "${sample_id}:${assembler}" }
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    publishDir "${launchDir}/${params.variant_analysis_calls_dir}/${sample_id}.${assembler}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)
    path(reference_fasta)
    path(reference_features_tsv)

    output:
    path("${sample_id}.${assembler}.orf_variants.tsv"), emit: variants_tsv
    path("${sample_id}.${assembler}.orf_indels.tsv"), emit: indels_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/call_orf_variants.py \\
      --reference-fasta ${reference_fasta.inspect()} \\
      --reference-features ${reference_features_tsv.inspect()} \\
      --canonical-orfs ${params.variant_analysis_canonical_orfs.inspect()} \\
      --sample-fasta ${consensus_fasta.inspect()} \\
      --sample-id ${sample_id.inspect()} \\
      --run-id ${params.variant_analysis_run_id.inspect()} \\
      --large-gap-threshold ${params.variant_analysis_large_gap_threshold} \\
      --output-variants ${sample_id}.${assembler}.orf_variants.tsv \\
      --output-indels ${sample_id}.${assembler}.orf_indels.tsv
    """
}
