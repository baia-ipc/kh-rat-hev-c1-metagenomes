/*
 * Compare assembler candidates and select one final recovery per sample.
 *
 * Method:
 * - collects remap summaries from all enabled assemblers
 * - ranks candidates with the configured comparison rule
 * - emits one selected-candidate and one final-status table
 *
 * Usage:
 *   Import `COMPARE_TAXONOMY_CANDIDATES` after remap summaries are available
 *   for all assembler candidates.
 *
 */
process COMPARE_TAXONOMY_CANDIDATES {
    label 'taxonomy_assembly_light'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true

    input:
    path(summary_tsvs)

    output:
    path("selected_candidates.tsv"), emit: selected_candidates
    path("final_status.tsv"), emit: final_status

    script:
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/compare_taxonomy_candidates.py \\
      ${summary_tsvs.collect { it.inspect() }.join(' ')} \\
      --output-tsv "selected_candidates.tsv" \\
      --status-tsv "final_status.tsv"
    """
}
