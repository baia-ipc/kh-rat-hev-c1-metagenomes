/*
 * Copy the selected draft, consensus, and coverage outputs into results.
 *
 * Method:
 * - reads the selected-candidate table
 * - copies selected assembly and consensus deliverables into results
 * - emits one copied-results summary table
 *
 * Usage:
 *   Import `EMIT_SELECTED_TAXONOMY_RESULTS` after candidate selection has
 *   finished.
 *
 */
process EMIT_SELECTED_TAXONOMY_RESULTS {
    label 'taxonomy_assembly_light'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"

    input:
    path(selection_tsv)

    output:
    path("selected_results.tsv"), emit: selected_results

    script:
    """
    python3 ${projectDir}/../scripts/taxonomy_assembly/emit_selected_taxonomy_results.py \\
      ${selection_tsv.inspect()} \\
      ${launchDir.inspect()} \\
      ${params.taxonomy_assembly_results_taxonomy_dir.inspect()} \\
      ${params.taxonomy_assembly_results_assembly_dir.inspect()} \\
      ${params.taxonomy_assembly_results_consensus_dir.inspect()} \\
      --no-assembly-copy \\
      --no-consensus-copy \\
      --summary-tsv "selected_results.tsv"
    """
}
