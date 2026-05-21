/*
 * Screen assembly contigs against the HEV panel and build one draft reference.
 *
 * Method:
 * - runs BLASTn of all contigs against the configured HEV panel
 * - summarizes all contig-level HEV evidence
 * - builds one sample-specific draft from supported contigs
 *
 * Usage:
 *   Import `IDENTIFY_HEV_DRAFT_REFERENCE` after each assembler has emitted a
 *   contig FASTA.
 *
 */
process IDENTIFY_HEV_DRAFT_REFERENCE {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_contig_id_dir}", mode: 'copy', overwrite: true, pattern: "contig_id/**", saveAs: { file -> file.replace('contig_id/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_draft_dir}", mode: 'copy', overwrite: true, pattern: "draft_reference/**", saveAs: { file -> file.replace('draft_reference/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.draft_summary.*"

    input:
    tuple val(sample_id), val(assembler), path(assembly_fasta), path(assembly_summary_tsv), path(assembly_summary_json)
    path(hev_panel)

    output:
    tuple val(sample_id), val(assembler), path("draft_reference/${assembler}/${sample_id}.${assembler}.draft.fasta"), path("metrics/${sample_id}.${assembler}.draft_summary.tsv"), path("metrics/${sample_id}.${assembler}.draft_summary.json"), emit: draft_reference
    tuple val(sample_id), val(assembler), path("contig_id/${assembler}/${sample_id}.${assembler}.contig_hits.tsv"), path("contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.tsv"), path("contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.json"), emit: contig_hits

    script:
    """
    mkdir -p contig_id/${assembler} draft_reference/${assembler} metrics

    if [[ -s ${assembly_fasta.inspect()} ]]; then
      blastn \\
        -query ${assembly_fasta.inspect()} \\
        -subject ${hev_panel.inspect()} \\
        -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \\
        > "contig_id/${assembler}/${sample_id}.${assembler}.blast.tsv"
    else
      : > "contig_id/${assembler}/${sample_id}.${assembler}.blast.tsv"
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/identify_hev_contigs.py \\
      ${sample_id.inspect()} \\
      ${assembler.inspect()} \\
      "contig_id/${assembler}/${sample_id}.${assembler}.blast.tsv" \\
      ${params.taxonomy_assembly_min_hev_hit_length.inspect()} \\
      ${params.taxonomy_assembly_min_hev_hit_identity.inspect()} \\
      --ambiguity-bitscore-fraction ${params.taxonomy_assembly_contig_ambiguity_bitscore_fraction.inspect()} \\
      --summary-json "contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.json" \\
      --summary-tsv "contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.tsv" \\
      --output-tsv "contig_id/${assembler}/${sample_id}.${assembler}.contig_hits.tsv"

    python3 ${projectDir}/../scripts/taxonomy_assembly/build_sample_specific_reference.py \\
      ${sample_id.inspect()} \\
      ${assembler.inspect()} \\
      ${assembly_fasta.inspect()} \\
      "contig_id/${assembler}/${sample_id}.${assembler}.contig_hits.tsv" \\
      ${params.taxonomy_assembly_scaffold_gap_size.inspect()} \\
      ${"${params.taxonomy_assembly_draft_dir}/${assembler}/${sample_id}.${assembler}.draft.fasta".inspect()} \\
      --ambiguity-bitscore-fraction ${params.taxonomy_assembly_contig_ambiguity_bitscore_fraction.inspect()} \\
      --overlap-min-bp ${params.taxonomy_assembly_overlap_min_bp.inspect()} \\
      --overlap-min-identity ${params.taxonomy_assembly_overlap_min_identity.inspect()} \\
      --draft-fasta "draft_reference/${assembler}/${sample_id}.${assembler}.draft.fasta" \\
      --summary-json "metrics/${sample_id}.${assembler}.draft_summary.json" \\
      --summary-tsv "metrics/${sample_id}.${assembler}.draft_summary.tsv"
    """
}
