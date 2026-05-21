/*
 * Build phylogenetic tree from consensus and reference sequences.
 *
 * Method:
 * - filters consensus sequences by quality metrics (depth, N%, coverage)
 * - combines filtered consensus with tree reference sequences
 * - aligns with mafft (L-INS-i algorithm)
 * - trims alignment with trimAl
 * - infers tree with IQ-TREE (MFP + bootstrap + SH-aLRT)
 * - generates MultiQC report
 *
 * Usage:
 *   Import `PHYLOGENETIC_ANALYSIS` into entrypoints or other workflows.
 *
 */
nextflow.enable.dsl = 2

include { FILTER_CONSENSUS_SEQUENCES } from '../modules/filter_consensus_sequences'
include { COMBINE_SEQUENCES_FOR_ALIGNMENT } from '../modules/combine_sequences_for_alignment'
include { RUN_MAFFT_ALIGNMENT } from '../modules/run_mafft_alignment'
include { RUN_TRIMAL_TRIMMING } from '../modules/run_trimal_trimming'
include { RUN_IQTREE_INFERENCE } from '../modules/run_iqtree_inference'
include { GENERATE_TREE_VISUALIZATION } from '../modules/generate_tree_visualization'
include { PREPARE_PHYLOGENETIC_ANALYSIS_MULTIQC_INPUTS } from '../modules/prepare_phylogenetic_analysis_multiqc_inputs'
include { RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT } from '../modules/run_phylogenetic_analysis_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

workflow PHYLOGENETIC_ANALYSIS {
    take:
    selected_candidates_tsv
    tree_refdata_dir

    main:
    methodsFile = file(codeRelativePath(params.phylogenetic_analysis_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.phylogenetic_analysis_diagram_svg.toString()))
    multiqcConfig = file(codeRelativePath(params.phylogenetic_analysis_multiqc_config.toString()))

    if (!methodsFile.exists()) {
        error("Phylogenetic analysis methods file `${params.phylogenetic_analysis_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Phylogenetic analysis workflow diagram `${params.phylogenetic_analysis_diagram_svg}` was not found.")
    }
    if (!multiqcConfig.exists()) {
        error("Phylogenetic analysis MultiQC config `${params.phylogenetic_analysis_multiqc_config}` was not found.")
    }

    // 1. Filter consensus by quality metrics
    filteredConsensus = FILTER_CONSENSUS_SEQUENCES(selected_candidates_tsv)

    // 2. Combine with references
    treeRefDir = file(runtimeRelativePath(tree_refdata_dir.toString()))
    treeRefMetadataFile = file(params.phylogenetic_analysis_tree_ref_metadata)
    combinedSequences = COMBINE_SEQUENCES_FOR_ALIGNMENT(
        filteredConsensus.consensus_fasta,
        treeRefDir,
        treeRefMetadataFile
    )

    // 3. Align
    alignment = RUN_MAFFT_ALIGNMENT(combinedSequences.combined_fasta)

    // 4. Trim
    trimmed = RUN_TRIMAL_TRIMMING(alignment.aligned_fasta)

    // 5. Build tree
    treeRefMetadata = file(params.phylogenetic_analysis_tree_ref_metadata)
    tree = RUN_IQTREE_INFERENCE(trimmed.trimmed_fasta, treeRefMetadata)

    // 6. Generate tree visualizations and statistics
    treeViz = GENERATE_TREE_VISUALIZATION(
        tree.tree_newick,
        tree.model_info,
        filteredConsensus.selection_tsv,
        alignment.aligned_fasta,
        trimmed.trimmed_fasta,
        treeRefMetadata
    )

    // 8. Prepare MultiQC inputs
    multiqcInputs = PREPARE_PHYLOGENETIC_ANALYSIS_MULTIQC_INPUTS(
        methodsFile,
        diagramFile,
        filteredConsensus.selection_tsv,
        alignment.aligned_fasta,
        trimmed.trimmed_fasta,
        tree.model_info,
        tree.tree_nexus,
        tree.tree_newick,
        treeRefMetadata,
        treeViz.tree_svg,
        treeViz.tree_png
    )

    // 9. Stage MultiQC inputs
    stagedMultiqcInputs = multiqcInputs.methods_html
        .mix(
            multiqcInputs.diagram_html,
            multiqcInputs.software_versions_tsv,
            multiqcInputs.filtering_table,
            multiqcInputs.alignment_table,
            multiqcInputs.trimming_table,
            multiqcInputs.tree_summary_table,
            multiqcInputs.tree_svg,
            multiqcInputs.tree_png,
        )
        .collect()

    // 10. Generate MultiQC report
    multiqcReport = RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
        params.phylogenetic_analysis_multiqc_outs_dir,
        params.phylogenetic_analysis_multiqc_results_dir,
        params.phylogenetic_analysis_multiqc_report_name
    )

    emit:
    filtered_consensus = filteredConsensus.consensus_fasta
    consensus_selection = filteredConsensus.selection_tsv
    alignment = alignment.aligned_fasta
    trimmed = trimmed.trimmed_fasta
    tree_newick = tree.tree_newick
    tree_nexus = tree.tree_nexus
    tree_contree = tree.contree
    tree_model_info = tree.model_info
    multiqc_report = multiqcReport.report_html
}
