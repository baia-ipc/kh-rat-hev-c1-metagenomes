/*
 * Prepare custom MultiQC inputs for assembly-first contig taxonomy selection.
 *
 * Method:
 * - creates compact methods and diagram HTML sections
 * - stages contig-selection, assembler-comparison, coverage, and selection
 *   tables for all samples and the active assembler
 * - creates the versions and output-locations tables
 *
 * Usage:
 *   Import `PREPARE_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_MULTIQC_INPUTS`
 *   after all per-sample summaries and selection tables are available.
 *
 */
process PREPARE_ASSEMBLY_AND_CONTIGS_TAXONOMY_SELECTION_MULTIQC_INPUTS {
    label 'taxonomy_assembly_light'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_multiqc_outs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(reference_manifest)
    path(assembly_summary_tsvs)
    path(contig_taxonomy_summary_tsvs)
    path(draft_summary_tsvs)
    path(remap_summary_tsvs)
    path(selected_candidates_tsv)
    path(coverage_plot_svgs)
    path(reference_depth_tsvs)

    output:
    path("assembly_and_contigs_taxonomy_selection.methods_summary.html"), emit: methods_html
    path("assembly_and_contigs_taxonomy_selection.pipeline_diagram.html"), emit: diagram_html
    path("assembly_and_contigs_taxonomy_selection.reference_coverage_plots.html"), emit: coverage_plots_html
    path("assembly_and_contigs_taxonomy_selection.output_locations.multiqc.tsv"), emit: locations_tsv
    path("assembly_and_contigs_taxonomy_selection.contig_taxonomy.multiqc.tsv"), emit: taxonomy_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.metaspades_contig_taxonomy.multiqc.tsv"), emit: metaspades_taxonomy_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.contig_selection.multiqc.tsv"), emit: contig_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.metaspades_contig_selection.multiqc.tsv"), emit: metaspades_contig_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.assembly_comparison.multiqc.tsv"), emit: assembly_comparison_tsv
    path("assembly_and_contigs_taxonomy_selection.metaspades_assembly_comparison.multiqc.tsv"), emit: metaspades_assembly_comparison_tsv
    path("assembly_and_contigs_taxonomy_selection.coverage_summary.multiqc.tsv"), emit: coverage_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.metaspades_coverage_summary.multiqc.tsv"), emit: metaspades_coverage_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.host_depleted_read_mapping_coverage.multiqc.tsv"), emit: host_depleted_read_mapping_coverage_tsv
    path("assembly_and_contigs_taxonomy_selection.selected_candidates.multiqc.tsv"), emit: selection_summary_tsv
    path("assembly_and_contigs_taxonomy_selection.metaspades_results.multiqc.tsv"), emit: metaspades_results_tsv
    path("assembly_and_contigs_taxonomy_selection.software_versions.multiqc.tsv"), emit: software_versions_tsv

    script:
    def assemblySummaryFiles = assembly_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def contigTaxonomyFiles = contig_taxonomy_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def draftSummaryFiles = draft_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def remapSummaryFiles = remap_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def selectedCandidatesName = selected_candidates_tsv.getName().inspect()
    def classifier = params.taxonomy_assembly_classifier.toString()
    def classifierDb = (
        classifier == 'kraken2'
            ? params.taxonomy_assembly_kraken_db.toString()
            : params.taxonomy_assembly_centrifuge_db.toString()
    )
    """
    shopt -s nullglob

    merge_tsv() {
      out_path="\$1"
      shift
      files=("\$@")
      if [[ \${#files[@]} -eq 0 ]]; then
        return 1
      fi
      cp "\${files[0]}" "\$out_path"
      for file_path in "\${files[@]:1}"; do
        tail -n +2 "\$file_path" >> "\$out_path"
      done
    }

    assembly_files=(${assemblySummaryFiles})
    contig_taxonomy_files=(${contigTaxonomyFiles})
    draft_files=(${draftSummaryFiles})
    remap_files=(${remapSummaryFiles})

    merge_tsv assembly_summary.tsv "\${assembly_files[@]}"
    if ! merge_tsv contig_taxonomy_summary.tsv "\${contig_taxonomy_files[@]}"; then
      printf 'Sample\tAssembler\tClassifier\tHuman contigs\tHuman bases\tRat contigs\tRat bases\tBacteria contigs\tBacteria bases\tArchaea contigs\tArchaea bases\tHepeviridae contigs\tHepeviridae bases\tOther viruses contigs\tOther viruses bases\tOther viruses taxonomy\n' > contig_taxonomy_summary.tsv
    fi
    if ! merge_tsv draft_summary.tsv "\${draft_files[@]}"; then
      printf 'Sample\tAssembler\tStatus\tSelected reference\tSelected reference length bp\tUsed contigs\tPlaced contigs\tTrimmed contig bp used\tReference covered bp\tOverlap merges\tOverlap conflicts\tMaximum reference gap bp\tDiscarded ambiguous contigs\tSelected HEV contigs\tSelected HEV total bp\tSelected HEV longest bp\tSelected HEV N50 bp\tDraft length bp\tDraft FASTA\n' > draft_summary.tsv
    fi
    if ! merge_tsv remap_summary.tsv "\${remap_files[@]}"; then
      printf 'Sample\tAssembler\tStatus\tSelected reference\tSelected reference length bp\tDraft length bp\tUsed contigs\tReference covered bp\tReference coverage breadth (%%)\tHEV span bp\tStrongest bitscore\tReference mean depth\tDraft remapping coverage breadth (%%)\tDraft remapping mean depth\tConsensus length bp\tDraft FASTA\tConsensus FASTA\tBAM\tDepth TSV\tCoverage TSV\n' > remap_summary.tsv
    fi
    if [[ ${selectedCandidatesName} != 'selected_candidates.tsv' ]]; then
      cp ${selectedCandidatesName} selected_candidates.tsv
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/prepare_assembly_and_contigs_taxonomy_selection_multiqc_inputs.py \
      ${methods_md.inspect()} \
      ${diagram_svg.inspect()} \
      ${reference_manifest.inspect()} \
      ${"${params.taxonomy_assembly_multiqc_results_dir}/${params.taxonomy_assembly_multiqc_report_name}".inspect()} \
      ${params.taxonomy_assembly_assembly_dir.inspect()} \
      ${params.taxonomy_assembly_contig_id_dir.inspect()} \
      ${params.taxonomy_assembly_draft_dir.inspect()} \
      ${params.taxonomy_assembly_coverage_dir.inspect()} \
      ${params.taxonomy_assembly_metrics_dir.inspect()} \
      ${"${projectDir}/../${params.taxonomy_assembly_env}".inspect()} \
      ${classifier.inspect()} \
      ${classifierDb.inspect()} \
      --methods-html "assembly_and_contigs_taxonomy_selection.methods_summary.html" \
      --diagram-html "assembly_and_contigs_taxonomy_selection.pipeline_diagram.html" \
      --coverage-plots-html "assembly_and_contigs_taxonomy_selection.reference_coverage_plots.html" \
      --locations-tsv "assembly_and_contigs_taxonomy_selection.output_locations.multiqc.tsv" \
      --taxonomy-summary-tsv "assembly_and_contigs_taxonomy_selection.contig_taxonomy.multiqc.tsv" \
      --megahit-taxonomy-summary-tsv "/dev/null" \
      --metaspades-taxonomy-summary-tsv "assembly_and_contigs_taxonomy_selection.metaspades_contig_taxonomy.multiqc.tsv" \
      --contig-summary-tsv "assembly_and_contigs_taxonomy_selection.contig_selection.multiqc.tsv" \
      --megahit-contig-summary-tsv "/dev/null" \
      --metaspades-contig-summary-tsv "assembly_and_contigs_taxonomy_selection.metaspades_contig_selection.multiqc.tsv" \
      --assembly-comparison-tsv "assembly_and_contigs_taxonomy_selection.assembly_comparison.multiqc.tsv" \
      --megahit-assembly-comparison-tsv "/dev/null" \
      --metaspades-assembly-comparison-tsv "assembly_and_contigs_taxonomy_selection.metaspades_assembly_comparison.multiqc.tsv" \
      --coverage-summary-tsv "assembly_and_contigs_taxonomy_selection.coverage_summary.multiqc.tsv" \
      --megahit-coverage-summary-tsv "/dev/null" \
      --metaspades-coverage-summary-tsv "assembly_and_contigs_taxonomy_selection.metaspades_coverage_summary.multiqc.tsv" \
      --host-depleted-read-mapping-coverage-tsv "assembly_and_contigs_taxonomy_selection.host_depleted_read_mapping_coverage.multiqc.tsv" \
      --selection-summary-tsv "assembly_and_contigs_taxonomy_selection.selected_candidates.multiqc.tsv" \
      --megahit-results-tsv "/dev/null" \
      --metaspades-results-tsv "assembly_and_contigs_taxonomy_selection.metaspades_results.multiqc.tsv" \
      --software-versions-tsv "assembly_and_contigs_taxonomy_selection.software_versions.multiqc.tsv"
    """
}
