/*
 * Compatibility alias for the reads-first taxonomy and assembly workflow.
 *
 * Method:
 * - re-exports the reads-taxonomy-selection-and-assembly workflow under the
 *   historical `taxonomy_assembly` name
 * - preserves the existing standalone wrapper and import sites while the
 *   taxonomy stage is split into explicit alternatives
 *
 * Usage:
 *   Import `RUN_TAXONOMY_ASSEMBLY` or `TAXONOMY_ASSEMBLY_CORE` only when
 *   compatibility with the previous workflow name is required.
 *
 */
nextflow.enable.dsl = 2

include {
    READS_TAXONOMY_SELECTION_AND_ASSEMBLY_CORE as READS_CORE
    RUN_READS_TAXONOMY_SELECTION_AND_ASSEMBLY as RUN_READS
} from './reads_taxonomy_selection_and_assembly_workflow'

workflow TAXONOMY_ASSEMBLY_CORE {
    take:
    human_depleted_reads
    trimmed_reads

    main:
    core = READS_CORE(human_depleted_reads, trimmed_reads)

    emit:
    classifier_summary = core.classifier_summary
    selected_candidates = core.selected_candidates
    final_status = core.final_status
    selected_results = core.selected_results
    multiqc_report = core.multiqc_report
}

workflow RUN_TAXONOMY_ASSEMBLY {
    main:
    run = RUN_READS()

    emit:
    validated_manifest = run.validated_manifest
    classifier_summary = run.classifier_summary
    selected_candidates = run.selected_candidates
    final_status = run.final_status
    selected_results = run.selected_results
    multiqc_report = run.multiqc_report
}
