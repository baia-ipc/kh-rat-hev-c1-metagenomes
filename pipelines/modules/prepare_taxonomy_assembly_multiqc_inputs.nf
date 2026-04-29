/*
 * Prepare custom MultiQC inputs for taxonomy assembly.
 *
 * Method:
 * - creates compact methods and diagram HTML sections
 * - stages published per-sample summary tables for all samples and assemblers
 * - creates the versions and output-locations tables
 *
 * Usage:
 *   Import `PREPARE_TAXONOMY_ASSEMBLY_MULTIQC_INPUTS` after all per-sample
 *   summaries and selection tables are available.
 *
 */
process PREPARE_TAXONOMY_ASSEMBLY_MULTIQC_INPUTS {
    label 'taxonomy_assembly_light'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_multiqc_outs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_md)
    path(diagram_svg)
    path(reference_manifest)
    path(classifier_summary_tsvs)
    path(assembly_summary_tsvs)
    path(draft_summary_tsvs)
    path(remap_summary_tsvs)
    path(selected_candidates_tsv)

    output:
    path("taxonomy_assembly.methods_summary.html"), emit: methods_html
    path("taxonomy_assembly.pipeline_diagram.html"), emit: diagram_html
    path("taxonomy_assembly.output_locations.multiqc.tsv"), emit: locations_tsv
    path("taxonomy_assembly.extraction_summary.multiqc.tsv"), emit: extraction_summary_tsv
    path("taxonomy_assembly.readset_summary.multiqc.tsv"), emit: readset_summary_tsv
    path("taxonomy_assembly.taxonomy_category_summary.multiqc.tsv"), emit: taxonomy_summary_tsv
    path("taxonomy_assembly.assembly_comparison.multiqc.tsv"), emit: assembly_comparison_tsv
    path("taxonomy_assembly.megahit_assembly_comparison.multiqc.tsv"), emit: megahit_assembly_comparison_tsv
    path("taxonomy_assembly.metaspades_assembly_comparison.multiqc.tsv"), emit: metaspades_assembly_comparison_tsv
    path("taxonomy_assembly.coverage_summary.multiqc.tsv"), emit: coverage_summary_tsv
    path("taxonomy_assembly.megahit_coverage_summary.multiqc.tsv"), emit: megahit_coverage_summary_tsv
    path("taxonomy_assembly.metaspades_coverage_summary.multiqc.tsv"), emit: metaspades_coverage_summary_tsv
    path("taxonomy_assembly.selected_candidates.multiqc.tsv"), emit: selection_summary_tsv
    path("taxonomy_assembly.megahit_results.multiqc.tsv"), emit: megahit_results_tsv
    path("taxonomy_assembly.metaspades_results.multiqc.tsv"), emit: metaspades_results_tsv
    path("taxonomy_assembly.software_versions.multiqc.tsv"), emit: software_versions_tsv

    script:
    def classifierSummaryFiles = classifier_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def assemblySummaryFiles = assembly_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def draftSummaryFiles = draft_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def remapSummaryFiles = remap_summary_tsvs.collect { it.getName().inspect() }.join(' ')
    def selectedCandidatesName = selected_candidates_tsv.getName().inspect()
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

    classifier_files=(${classifierSummaryFiles})
    assembly_files=(${assemblySummaryFiles})
    draft_files=(${draftSummaryFiles})
    remap_files=(${remapSummaryFiles})

    merge_tsv classifier_summary.tsv "\${classifier_files[@]}"
    merge_tsv assembly_summary.tsv "\${assembly_files[@]}"
    if ! merge_tsv draft_summary.tsv "\${draft_files[@]}"; then
      printf 'Sample\tAssembler\tStatus\tSelected reference\tSelected reference length bp\tUsed contigs\tPlaced contigs\tTrimmed contig bp used\tReference covered bp\tOverlap merges\tOverlap conflicts\tMaximum reference gap bp\tDiscarded ambiguous contigs\tSelected HEV contigs\tSelected HEV total bp\tSelected HEV longest bp\tSelected HEV N50 bp\tConflict left contigs\tConflict right contigs\tConflict left ref interval\tConflict right ref interval\tConflict left orientation\tConflict right orientation\tConflict overlap bp\tConflict overlap identity (%%)\tDraft length bp\tDraft FASTA\n' > draft_summary.tsv
    fi
    if ! merge_tsv remap_summary.tsv "\${remap_files[@]}"; then
      printf 'Sample\tAssembler\tStatus\tSelected reference\tSelected reference length bp\tDraft length bp\tUsed contigs\tReference covered bp\tReference coverage breadth (%%)\tHEV span bp\tStrongest bitscore\tReference mean depth\tDraft remapping coverage breadth (%%)\tDraft remapping mean depth\tConsensus length bp\tDraft FASTA\tConsensus FASTA\tBAM\tDepth TSV\tCoverage TSV\n' > remap_summary.tsv
    fi
    if [[ ${selectedCandidatesName} != 'selected_candidates.tsv' ]]; then
      cp ${selectedCandidatesName} selected_candidates.tsv
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/prepare_taxonomy_assembly_multiqc_inputs.py \
      ${methods_md.inspect()} \
      ${diagram_svg.inspect()} \
      ${reference_manifest.inspect()} \
      ${"${params.taxonomy_assembly_multiqc_results_dir}/${params.taxonomy_assembly_multiqc_report_name}".inspect()} \
      ${params.taxonomy_assembly_kraken_dir.inspect()} \
      ${params.taxonomy_assembly_reads_dir.inspect()} \
      ${params.taxonomy_assembly_assembly_dir.inspect()} \
      ${params.taxonomy_assembly_coverage_dir.inspect()} \
      ${params.taxonomy_assembly_metrics_dir.inspect()} \
      ${"${projectDir}/../${params.taxonomy_assembly_env}".inspect()} \
      ${params.taxonomy_assembly_classifier.inspect()} \
      ${(params.taxonomy_assembly_classifier.toString().trim() == 'centrifuge' ? params.taxonomy_assembly_centrifuge_db : params.taxonomy_assembly_kraken_db).inspect()} \
      --methods-html "taxonomy_assembly.methods_summary.html" \
      --diagram-html "taxonomy_assembly.pipeline_diagram.html" \
      --locations-tsv "taxonomy_assembly.output_locations.multiqc.tsv" \
      --extraction-summary-tsv "taxonomy_assembly.extraction_summary.multiqc.tsv" \
      --readset-summary-tsv "taxonomy_assembly.readset_summary.multiqc.tsv" \
      --taxonomy-summary-tsv "taxonomy_assembly.taxonomy_category_summary.multiqc.tsv" \
      --assembly-comparison-tsv "taxonomy_assembly.assembly_comparison.multiqc.tsv" \
      --megahit-assembly-comparison-tsv "taxonomy_assembly.megahit_assembly_comparison.multiqc.tsv" \
      --metaspades-assembly-comparison-tsv "taxonomy_assembly.metaspades_assembly_comparison.multiqc.tsv" \
      --coverage-summary-tsv "taxonomy_assembly.coverage_summary.multiqc.tsv" \
      --megahit-coverage-summary-tsv "taxonomy_assembly.megahit_coverage_summary.multiqc.tsv" \
      --metaspades-coverage-summary-tsv "taxonomy_assembly.metaspades_coverage_summary.multiqc.tsv" \
      --selection-summary-tsv "taxonomy_assembly.selected_candidates.multiqc.tsv" \
      --megahit-results-tsv "taxonomy_assembly.megahit_results.multiqc.tsv" \
      --metaspades-results-tsv "taxonomy_assembly.metaspades_results.multiqc.tsv" \
      --software-versions-tsv "taxonomy_assembly.software_versions.multiqc.tsv"
    """
}
