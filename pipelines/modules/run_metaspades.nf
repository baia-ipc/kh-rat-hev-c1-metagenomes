/*
 * Assemble classifier-enriched reads with metaSPAdes.
 *
 * Method:
 * - runs metaSPAdes on one extracted paired library
 * - emits the final contig FASTA
 * - summarizes the assembly into one machine-readable table
 *
 * Usage:
 *   Import `RUN_METASPADES` when metaSPAdes is enabled for taxonomy assembly.
 *
 */
process RUN_METASPADES {
    label 'taxonomy_assembly_heavy'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_assembly_dir}", mode: 'copy', overwrite: true, pattern: "assembly/**", saveAs: { file -> file.replace('assembly/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.metaspades.assembly_summary.*"

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    tuple val(sample_id), val('metaspades'), path("assembly/metaspades/${sample_id}.metaspades.contigs.fa"), path("metrics/${sample_id}.metaspades.assembly_summary.tsv"), path("metrics/${sample_id}.metaspades.assembly_summary.json"), emit: assembly

    script:
    """
    mkdir -p assembly/metaspades metrics
    rm -rf metaspades_run

    if [[ ! -s ${read1.inspect()} || ! -s ${read2.inspect()} ]]; then
      : > "assembly/metaspades/${sample_id}.metaspades.contigs.fa"
    else
      set +e
      metaspades.py \\
        -1 ${read1.inspect()} \\
        -2 ${read2.inspect()} \\
        -o metaspades_run \\
        -t ${task.cpus}
      exit_code=\$?
      set -e
      if [[ \$exit_code -ne 0 ]]; then
        echo "metaSPAdes failed for ${sample_id} with exit code \$exit_code" >&2
        exit \$exit_code
      elif [[ -s metaspades_run/contigs.fasta ]]; then
        cp metaspades_run/contigs.fasta "assembly/metaspades/${sample_id}.metaspades.contigs.fa"
      else
        : > "assembly/metaspades/${sample_id}.metaspades.contigs.fa"
      fi
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/summarize_assembly_fasta.py \\
      ${sample_id.inspect()} \\
      metaspades \\
      "assembly/metaspades/${sample_id}.metaspades.contigs.fa" \\
      ${"${params.taxonomy_assembly_assembly_dir}/metaspades/${sample_id}.metaspades.contigs.fa".inspect()} \\
      --summary-json "metrics/${sample_id}.metaspades.assembly_summary.json" \\
      --summary-tsv "metrics/${sample_id}.metaspades.assembly_summary.tsv"
    """
}
