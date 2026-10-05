/*
 * Check which selected HEV-C1 reference genomes carry each cohort-shared substitution.
 *
 * Method:
 * - looks up every shared substitution in the sample-vs-C1 comparison table
 *   and writes one Yes/No table per selected reference plus per-reference
 *   and overall summaries
 * - aligns each selected reference genome to the variant-calling reference to
 *   report its actual base, and why a "No" is not a match
 *
 * Usage:
 *   Import `COMPARE_SHARED_VARIANTS_TO_C1_REFERENCES` after FIND_SHARED_VARIANTS
 *   and COMPARE_ORF_VARIANTS_TO_C1_REFERENCES.
 *
 */
process COMPARE_SHARED_VARIANTS_TO_C1_REFERENCES {
    label 'variant_analysis_light'
    conda "${projectDir}/../${params.variant_analysis_env}"
    // saveAs drops the task-local `shared_vs_c1/` prefix so the tables land
    // directly in the configured directory.
    publishDir "${launchDir}/${params.variant_analysis_shared_vs_c1_dir}", mode: 'copy', overwrite: true,
        saveAs: { fn -> new File(fn).name }

    input:
    path(shared_tsv)
    path(comparison_tsv)
    path(reference_fasta)
    path(c1_fastas)

    output:
    path('shared_vs_c1/*.tsv'), emit: shared_vs_c1_tsvs

    script:
    """
    python3 ${projectDir}/../scripts/variant_analysis/compare_shared_variants_to_c1_references.py \\
      --shared-variants ${shared_tsv.inspect()} \\
      --comparison-tsv ${comparison_tsv.inspect()} \\
      --reference-accessions ${params.variant_analysis_shared_vs_c1_accessions.inspect()} \\
      --reference-fasta ${reference_fasta.inspect()} \\
      --output-dir shared_vs_c1 \\
      ${c1_fastas.collect { fasta -> fasta.toString().inspect() }.join(' ')}
    """
}
