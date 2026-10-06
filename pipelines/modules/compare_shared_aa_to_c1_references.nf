/*
 * Check, at the amino-acid level, which selected HEV-C1 reference genomes carry
 * each cohort-shared missense substitution.
 *
 * Method:
 * - complements COMPARE_SHARED_VARIANTS_TO_C1_REFERENCES, which answers the
 *   nucleotide question ("does this genome carry this exact base change?");
 *   a different codon change can yield the same residue, so a nucleotide "No"
 *   does not establish that the amino acid differs
 * - aligns each selected reference genome to the variant-calling reference,
 *   translates the codon at each shared missense substitution, and compares
 *   the residue rather than the base
 * - reuses variant_analysis_shared_vs_c1_accessions, so both comparisons are
 *   always run over the same set of reference genomes
 *
 * Usage:
 *   Import `COMPARE_SHARED_AA_TO_C1_REFERENCES` after FIND_SHARED_VARIANTS.
 *
 */
process COMPARE_SHARED_AA_TO_C1_REFERENCES {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    // saveAs drops the task-local `shared_aa_vs_c1/` prefix so the table lands
    // directly in the configured directory.
    publishDir "${launchDir}/${params.variant_analysis_shared_aa_vs_c1_dir}", mode: 'copy', overwrite: true,
        saveAs: { fn -> new File(fn).name }

    input:
    path(shared_tsv)
    path(reference_fasta)
    path(reference_features_tsv)
    path(c1_fastas)

    output:
    path('shared_aa_vs_c1/*.tsv'), emit: shared_aa_vs_c1_tsv

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/compare_shared_aa_to_c1_references.py \\
      --shared-variants ${shared_tsv.inspect()} \\
      --reference-accessions ${params.variant_analysis_shared_vs_c1_accessions.inspect()} \\
      --reference-fasta ${reference_fasta.inspect()} \\
      --reference-features ${reference_features_tsv.inspect()} \\
      --output-dir shared_aa_vs_c1 \\
      ${c1_fastas.collect { fasta -> fasta.toString().inspect() }.join(' ')}
    """
}
