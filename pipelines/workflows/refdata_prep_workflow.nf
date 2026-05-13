/*
 * Prepare unchanged reference assets from the manifest.
 *
 * Method:
 * - reads the reference manifest
 * - dispatches nucleotide and assembly accessions to the appropriate download
 *   modules
 * - validates retrieved assets
 * - emits the refdata inventory
 *
 * Usage:
 *   Import `PREP_REFDATA` into entrypoints or other workflows that need the
 *   refdata-preparation logic.
 *
 */
nextflow.enable.dsl = 2

include { DOWNLOAD_NUCLEOTIDE_ACCESSION } from '../modules/download_nucleotide_accession'
include { DOWNLOAD_GENOME_ASSEMBLY } from '../modules/download_genome_assembly'
include { VALIDATE_REFERENCE_ASSET } from '../modules/validate_reference_asset'
include { EMIT_REFDATA_INVENTORY } from '../modules/emit_refdata_inventory'
include { PREPARE_REFDATA_PREP_MULTIQC_INPUTS } from '../modules/prepare_refdata_prep_multiqc_inputs'
include { RUN_MULTIQC_REPORT } from '../modules/run_multiqc_report'

def codeRelativePath(relativePath) {
    new File(projectDir.toString(), "../${relativePath}").canonicalPath
}

def runtimeRelativePath(relativePath) {
    new File(launchDir.toString(), relativePath.toString()).canonicalPath
}

def referenceManifestChannel() {
    Channel
        .fromPath(runtimeRelativePath(params.reference_manifest.toString()), checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            def accessionKind = row.accession_kind?.trim()
            if (!(accessionKind in ['nucleotide', 'genome_assembly'])) {
                error("Unsupported accession_kind `${accessionKind}` for reference `${row.reference_id}` in `${params.reference_manifest}`.")
            }
            [
                reference_id : row.reference_id?.trim(),
                organism     : row.organism?.trim(),
                accession    : row.accession?.trim(),
                accession_kind: accessionKind,
                intended_use : row.intended_use?.trim(),
                notes        : row.notes?.trim()
            ]
        }
}

workflow PREP_REFDATA {
    main:
    multiqcConfig = file(codeRelativePath(params.refdata_prep_multiqc_config.toString()))
    methodsFile = file(codeRelativePath(params.refdata_prep_methods_file.toString()))
    diagramFile = file(codeRelativePath(params.refdata_prep_diagram_svg.toString()))

    if (!multiqcConfig.exists()) {
        error("MultiQC config `${params.refdata_prep_multiqc_config}` was not found.")
    }
    if (!methodsFile.exists()) {
        error("Methods paragraph `${params.refdata_prep_methods_file}` was not found.")
    }
    if (!diagramFile.exists()) {
        error("Workflow diagram `${params.refdata_prep_diagram_svg}` was not found.")
    }

    nucleotide_downloads = DOWNLOAD_NUCLEOTIDE_ACCESSION(
        referenceManifestChannel().filter { meta -> meta.reference_id && meta.accession_kind == 'nucleotide' }
    )

    assembly_downloads = DOWNLOAD_GENOME_ASSEMBLY(
        referenceManifestChannel().filter { meta -> meta.reference_id && meta.accession_kind == 'genome_assembly' }
    )

    validation_records = VALIDATE_REFERENCE_ASSET(nucleotide_downloads.mix(assembly_downloads))
    inventoryStep = EMIT_REFDATA_INVENTORY(validation_records.collect())
    inventory = inventoryStep.inventory_tsv
    multiqcInputs = PREPARE_REFDATA_PREP_MULTIQC_INPUTS(methodsFile, diagramFile, inventory)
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
        params.refdata_prep_multiqc_outs_dir,
        params.refdata_prep_multiqc_results_dir,
        params.refdata_prep_multiqc_report_name
    )

    emit:
    inventory = inventory
    multiqc_report = multiqcReport.report_html
}
