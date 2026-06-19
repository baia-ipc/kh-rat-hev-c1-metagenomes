/*
 * Screen assembled contigs with minimap2 plus the selected broad classifier.
 *
 * Method:
 * - aligns contigs to rat reference with minimap2
 * - screens the same contigs against the HEV panel with BLASTn
 * - classifies the same contigs with Kraken2 or Centrifuge for broad residual
 *   taxonomy after host and HEV screening
 * - emits the merged contig-taxonomy summary, HEV contig table, and one draft
 *   reference per assembler
 *
 * Usage:
 *   Import `SCREEN_ASSEMBLY_CONTIGS_WITH_MINIMAP2` in the assembly-first
 *   workflow when rat/HEV alignment evidence should drive contig selection.
 *
 */
process SCREEN_ASSEMBLY_CONTIGS_WITH_MINIMAP2 {
    label 'taxonomy_assembly_heavy'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_contig_id_dir}", mode: 'copy', overwrite: true, pattern: "contig_id/**", saveAs: { file -> file.replace('contig_id/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_draft_dir}", mode: 'copy', overwrite: true, pattern: "draft_reference/**", saveAs: { file -> file.replace('draft_reference/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.contig_taxonomy.*"
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.draft_summary.*"

    input:
    tuple val(sample_id), val(assembler), path(assembly_fasta), path(assembly_summary_tsv), path(assembly_summary_json), val(rat_meta), path(rat_index), path(hev_panel)

    output:
    tuple val(sample_id), val(assembler), path("metrics/${sample_id}.${assembler}.contig_taxonomy.summary.tsv"), path("metrics/${sample_id}.${assembler}.contig_taxonomy.summary.json"), emit: summary
    tuple val(sample_id), val(assembler), path("draft_reference/${assembler}/${sample_id}.${assembler}.draft.fasta"), path("metrics/${sample_id}.${assembler}.draft_summary.tsv"), path("metrics/${sample_id}.${assembler}.draft_summary.json"), emit: draft_reference
    tuple val(sample_id), val(assembler), path("contig_id/${assembler}/${sample_id}.${assembler}.contig_hits.tsv"), path("contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.tsv"), path("contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.json"), emit: contig_hits

    script:
    def classifier = params.taxonomy_assembly_classifier.toString().trim()
    def classifierDb = classifier == 'centrifuge'
        ? params.taxonomy_assembly_centrifuge_db
        : params.taxonomy_assembly_kraken_db
    def classifierPrefix = "contig_id/${assembler}/${sample_id}.${assembler}.${classifier}"
    """
    mkdir -p contig_id/${assembler} draft_reference/${assembler} metrics

    if [[ -s ${assembly_fasta.inspect()} ]]; then
      minimap2 -x ${params.taxonomy_assembly_minimap2_preset.inspect()} -t ${task.cpus} ${rat_index.inspect()} ${assembly_fasta.inspect()} > "contig_id/${assembler}/${sample_id}.${assembler}.rat.minimap2.paf"
      blastn \\
        -query ${assembly_fasta.inspect()} \\
        -subject ${hev_panel.inspect()} \\
        -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \\
        > "contig_id/${assembler}/${sample_id}.${assembler}.hev.blast.tsv"

      if [[ ${classifier.inspect()} == 'none' ]]; then
        : > "${classifierPrefix}.classification.tsv"
        : > "${classifierPrefix}.report.tsv"
      elif [[ ${classifier.inspect()} == 'centrifuge' ]]; then
        centrifuge \\
          -x ${classifierDb.inspect()} \\
          -f \\
          -U ${assembly_fasta.inspect()} \\
          -S "${classifierPrefix}.classification.tsv" \\
          --report-file "${classifierPrefix}.report.tsv" \\
          -p ${task.cpus}
      else
        kraken2 \\
          --db ${classifierDb.inspect()} \\
          --threads ${task.cpus} \\
          --report "${classifierPrefix}.report.tsv" \\
          --output "${classifierPrefix}.classification.tsv" \\
          ${assembly_fasta.inspect()}
      fi
    else
      : > "contig_id/${assembler}/${sample_id}.${assembler}.rat.minimap2.paf"
      : > "contig_id/${assembler}/${sample_id}.${assembler}.hev.blast.tsv"
      : > "${classifierPrefix}.classification.tsv"
      : > "${classifierPrefix}.report.tsv"
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/screen_assembly_contigs.py \\
      ${sample_id.inspect()} \\
      ${assembler.inspect()} \\
      ${classifier.inspect()} \\
      "${classifierPrefix}.classification.tsv" \\
      "${classifierPrefix}.report.tsv" \\
      ${classifierDb.inspect()} \\
      ${assembly_fasta.inspect()} \\
      "contig_id/${assembler}/${sample_id}.${assembler}.rat.minimap2.paf" \\
      "contig_id/${assembler}/${sample_id}.${assembler}.hev.blast.tsv" \\
      --hev-c1-taxid ${params.taxonomy_assembly_hev_c1_taxid.inspect()} \\
      --min-hev-hit-length ${params.taxonomy_assembly_min_hev_hit_length.inspect()} \\
      --min-hev-hit-identity ${params.taxonomy_assembly_min_hev_hit_identity.inspect()} \\
      --min-host-hit-length ${params.taxonomy_assembly_min_host_hit_length.inspect()} \\
      --min-host-hit-identity ${params.taxonomy_assembly_min_host_hit_identity.inspect()} \\
      --min-host-query-coverage ${params.taxonomy_assembly_min_host_query_coverage.inspect()} \\
      --ambiguity-bitscore-fraction ${params.taxonomy_assembly_contig_ambiguity_bitscore_fraction.inspect()} \\
      --summary-json "metrics/${sample_id}.${assembler}.contig_taxonomy.summary.json" \\
      --summary-tsv "metrics/${sample_id}.${assembler}.contig_taxonomy.summary.tsv" \\
      --identify-summary-json "contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.json" \\
      --identify-summary-tsv "contig_id/${assembler}/${sample_id}.${assembler}.identify_summary.tsv" \\
      --contig-hits-tsv "contig_id/${assembler}/${sample_id}.${assembler}.contig_hits.tsv"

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
