/*
 * Classify host-depleted reads with Kraken2 and extract retained read pairs.
 *
 * Method:
 * - runs Kraken2 on paired host-depleted reads
 * - normalizes the classifier output into one summary table
 * - extracts paired reads retained for downstream assembly
 *
 * Usage:
 *   Import `RUN_KRAKEN2_EXTRACT` when Kraken2 is the selected classifier
 *   backend for taxonomy assembly.
 *
 */
process RUN_KRAKEN2_EXTRACT {
    label 'taxonomy_assembly_tool'
    conda "/home/baia/prj/hev-c1/code-test/${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_kraken_dir}", mode: 'copy', overwrite: true, pattern: "kraken/*"
    publishDir "${launchDir}/${params.taxonomy_assembly_reads_dir}", mode: 'copy', overwrite: true, pattern: "reads/*"
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.kraken2.*"

    input:
    tuple val(sample_id), path(read1), path(read2), val(classification_gate)

    output:
    tuple val(sample_id), path("reads/${sample_id}.kraken2.extracted.R1.fastq.gz"), path("reads/${sample_id}.kraken2.extracted.R2.fastq.gz"), emit: extracted_reads
    tuple val(sample_id), path("metrics/${sample_id}.kraken2.summary.tsv"), emit: summary_tsv
    tuple val(sample_id), path("metrics/${sample_id}.kraken2.summary.json"), emit: summary_json
    tuple val(sample_id), path("kraken/${sample_id}.kraken2.report.tsv"), emit: report_tsv

    script:
    """
    mkdir -p kraken reads metrics

    kraken2 \\
      --db ${params.taxonomy_assembly_kraken_db.inspect()} \\
      --paired \\
      --threads ${task.cpus} \\
      --report "kraken/${sample_id}.kraken2.report.tsv" \\
      --output "kraken/${sample_id}.kraken2.classification.tsv" \\
      ${read1.inspect()} \\
      ${read2.inspect()}

    python3 ${projectDir}/../scripts/taxonomy_assembly/classify_and_extract_reads.py \\
      ${sample_id.inspect()} \\
      kraken2 \\
      "kraken/${sample_id}.kraken2.classification.tsv" \\
      "kraken/${sample_id}.kraken2.report.tsv" \\
      ${params.taxonomy_assembly_kraken_db.inspect()} \\
      ${read1.inspect()} \\
      ${read2.inspect()} \\
      ${params.taxonomy_assembly_read_selection_taxid.inspect()} \\
      "reads/${sample_id}.kraken2.extracted.R1.fastq.gz" \\
      "reads/${sample_id}.kraken2.extracted.R2.fastq.gz" \\
      --hev-c1-taxid ${params.taxonomy_assembly_hev_c1_taxid.inspect()} \\
      --summary-json "metrics/${sample_id}.kraken2.summary.json" \\
      --summary-tsv "metrics/${sample_id}.kraken2.summary.tsv"
    """
}
