/*
 * Prepare tree reference sequences from accession list.
 *
 * Method:
 * - reads the tree reference accessions TSV
 * - downloads nucleotide sequences for phylogenetic tree construction
 * - validates retrieved assets
 * - emits the tree refdata inventory
 *
 * Usage:
 *   Import `PREP_TREE_REFDATA` into entrypoints or other workflows that need the
 *   tree-refdata-preparation logic.
 *
 */
nextflow.enable.dsl = 2

include { DOWNLOAD_TREE_REFERENCE_ACCESSION } from '../modules/download_tree_reference_accession'
include { VALIDATE_TREE_REFERENCE_ASSET } from '../modules/validate_tree_reference_asset'
include { EMIT_TREE_REFDATA_INVENTORY } from '../modules/emit_tree_refdata_inventory'
include { PREPARE_TREE_REFDATA_PREP_MULTIQC_INPUTS } from '../modules/prepare_tree_refdata_prep_multiqc_inputs'
include { RUN_MULTIQC_REPORT } from '../modules/run_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

def treeRefAccessionsChannel() {
    Channel
        .fromPath(runtimeRelativePath(params.tree_ref_accessions.toString()), checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            [
                reference_id : row.reference_accession?.trim(),
                organism     : row.genotype?.trim(),
                accession    : row.reference_accession?.trim(),
                accession_kind: 'nucleotide',
                intended_use : 'tree_reference',
                notes        : row.genotype?.trim()
            ]
        }
}

workflow PREP_TREE_REFDATA {
    main:
    multiqcConfig = file(codeRelativePath(params.tree_refdata_prep_multiqc_config.toString()))
    methodsFile = file(codeRelativePath(params.tree_refdata_prep_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.tree_refdata_prep_diagram_svg.toString()))

    if (!multiqcConfig.exists()) {
        error("MultiQC config `${params.tree_refdata_prep_multiqc_config}` was not found.")
    }
    if (!methodsFile.exists()) {
        error("Methods paragraph `${params.tree_refdata_prep_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Workflow diagram `${params.tree_refdata_prep_diagram_svg}` was not found.")
    }

    tree_downloads = DOWNLOAD_TREE_REFERENCE_ACCESSION(treeRefAccessionsChannel())
    validation_records = VALIDATE_TREE_REFERENCE_ASSET(tree_downloads)
    inventoryStep = EMIT_TREE_REFDATA_INVENTORY(validation_records.collect())
    inventory = inventoryStep.inventory_tsv
    multiqcInputs = PREPARE_TREE_REFDATA_PREP_MULTIQC_INPUTS(methodsFile, diagramFile, inventory)
    stagedMultiqcInputs = inventory
        .mix(
            multiqcInputs.methods_html,
            multiqcInputs.diagram_html,
            multiqcInputs.locations_tsv,
            multiqcInputs.software_versions_tsv,
        )
        .collect()
    multiqcReport = RUN_MULTIQC_REPORT(
        multiqcConfig,
        stagedMultiqcInputs,
        params.tree_refdata_prep_multiqc_outs_dir,
        params.tree_refdata_prep_multiqc_results_dir,
        params.tree_refdata_prep_multiqc_report_name
    )

    emit:
    inventory = inventory
    multiqc_report = multiqcReport.report_html
}
