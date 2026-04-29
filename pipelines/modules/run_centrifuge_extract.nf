/*
 * Classify host-depleted reads with Centrifuge and extract retained pairs.
 *
 * Method:
 * - runs Centrifuge on paired host-depleted reads
 * - normalizes the classifier output into one summary table
 * - extracts paired reads retained for downstream assembly
 *
 * Usage:
 *   Import `RUN_CENTRIFUGE_EXTRACT` when Centrifuge is the selected classifier
 *   backend for taxonomy assembly.
 *
 */
process RUN_CENTRIFUGE_EXTRACT {
    label 'taxonomy_assembly_tool'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_kraken_dir}", mode: 'copy', overwrite: true, pattern: "centrifuge/*"
    publishDir "${launchDir}/${params.taxonomy_assembly_reads_dir}", mode: 'copy', overwrite: true, pattern: "reads/*"
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.centrifuge.*"

    input:
    tuple val(sample_id), path(read1), path(read2), val(classification_gate)

    output:
    tuple val(sample_id), path("reads/${sample_id}.centrifuge.extracted.R1.fastq.gz"), path("reads/${sample_id}.centrifuge.extracted.R2.fastq.gz"), emit: extracted_reads
    tuple val(sample_id), path("metrics/${sample_id}.centrifuge.summary.tsv"), emit: summary_tsv
    tuple val(sample_id), path("metrics/${sample_id}.centrifuge.summary.json"), emit: summary_json
    tuple val(sample_id), path("centrifuge/${sample_id}.centrifuge.report.tsv"), emit: report_tsv

    script:
    """
    mkdir -p centrifuge reads metrics

    centrifuge \\
      -x ${params.taxonomy_assembly_centrifuge_db.inspect()} \\
      -1 ${read1.inspect()} \\
      -2 ${read2.inspect()} \\
      -S "centrifuge/${sample_id}.centrifuge.classification.tsv" \\
      --report-file "centrifuge/${sample_id}.centrifuge.report.tsv" \\
      -p ${task.cpus}

    python3 ${projectDir}/../scripts/taxonomy_assembly/classify_and_extract_reads.py \\
      ${sample_id.inspect()} \\
      centrifuge \\
      "centrifuge/${sample_id}.centrifuge.classification.tsv" \\
      "centrifuge/${sample_id}.centrifuge.report.tsv" \\
      ${params.taxonomy_assembly_centrifuge_db.inspect()} \\
      ${read1.inspect()} \\
      ${read2.inspect()} \\
      ${params.taxonomy_assembly_read_selection_taxid.inspect()} \\
      "reads/${sample_id}.centrifuge.extracted.R1.fastq.gz" \\
      "reads/${sample_id}.centrifuge.extracted.R2.fastq.gz" \\
      --hev-c1-taxid ${params.taxonomy_assembly_hev_c1_taxid.inspect()} \\
      --summary-json "metrics/${sample_id}.centrifuge.summary.json" \\
      --summary-tsv "metrics/${sample_id}.centrifuge.summary.tsv"
    """
}
