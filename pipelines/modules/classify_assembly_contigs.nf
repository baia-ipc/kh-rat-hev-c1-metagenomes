/*
 * Classify assembled contigs and summarize broad taxonomy categories.
 *
 * Method:
 * - classifies one assembly FASTA with the selected taxonomy backend
 * - summarizes contig counts and bases across broad categories
 * - publishes raw contig-classifier outputs together with one summary table
 *
 * Usage:
 *   Import `CLASSIFY_ASSEMBLY_CONTIGS` when assembly-first reporting should
 *   include broad contig taxonomy by kingdom / viral bucket.
 *
 */
process CLASSIFY_ASSEMBLY_CONTIGS {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_contig_id_dir}", mode: 'copy', overwrite: true, pattern: "contig_taxonomy/**", saveAs: { file -> file.replace('contig_taxonomy/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.contig_taxonomy.*"

    input:
    tuple val(sample_id), val(assembler), path(assembly_fasta), path(assembly_summary_tsv), path(assembly_summary_json)

    output:
    tuple val(sample_id), val(assembler), path("metrics/${sample_id}.${assembler}.contig_taxonomy.summary.tsv"), path("metrics/${sample_id}.${assembler}.contig_taxonomy.summary.json"), emit: summary

    script:
    def classifier = params.taxonomy_assembly_classifier.toString().trim()
    def classifierDb = classifier == 'centrifuge'
        ? params.taxonomy_assembly_centrifuge_db
        : params.taxonomy_assembly_kraken_db
    """
    mkdir -p contig_taxonomy/${assembler} metrics

    if [[ ! -s ${assembly_fasta.inspect()} ]]; then
      : > "contig_taxonomy/${assembler}/${sample_id}.${assembler}.${classifier}.classification.tsv"
    elif [[ ${classifier.inspect()} == 'centrifuge' ]]; then
      centrifuge \\
        -x ${classifierDb.inspect()} \\
        -f \\
        -U ${assembly_fasta.inspect()} \\
        -S "contig_taxonomy/${assembler}/${sample_id}.${assembler}.centrifuge.classification.tsv" \\
        --report-file "contig_taxonomy/${assembler}/${sample_id}.${assembler}.centrifuge.report.tsv" \\
        -p ${task.cpus}
    else
      kraken2 \\
        --db ${classifierDb.inspect()} \\
        --threads ${task.cpus} \\
        --report "contig_taxonomy/${assembler}/${sample_id}.${assembler}.kraken2.report.tsv" \\
        --output "contig_taxonomy/${assembler}/${sample_id}.${assembler}.kraken2.classification.tsv" \\
        ${assembly_fasta.inspect()}
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/summarize_contig_taxonomy.py \\
      ${sample_id.inspect()} \\
      ${assembler.inspect()} \\
      ${classifier.inspect()} \\
      "contig_taxonomy/${assembler}/${sample_id}.${assembler}.${classifier}.classification.tsv" \\
      ${classifierDb.inspect()} \\
      ${assembly_fasta.inspect()} \\
      --hev-c1-taxid ${params.taxonomy_assembly_hev_c1_taxid.inspect()} \\
      --summary-json "metrics/${sample_id}.${assembler}.contig_taxonomy.summary.json" \\
      --summary-tsv "metrics/${sample_id}.${assembler}.contig_taxonomy.summary.tsv"
    """
}
