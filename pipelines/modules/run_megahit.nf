/*
 * Assemble classifier-enriched reads with MEGAHIT.
 *
 * Method:
 * - runs MEGAHIT on one extracted paired library
 * - emits the final contig FASTA
 * - summarizes the assembly into one machine-readable table
 *
 * Usage:
 *   Import `RUN_MEGAHIT` when MEGAHIT is enabled for taxonomy assembly.
 *
 */
process RUN_MEGAHIT {
    label 'taxonomy_assembly_heavy'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_assembly_dir}", mode: 'copy', overwrite: true, pattern: "assembly/**", saveAs: { file -> file.replace('assembly/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.megahit.assembly_summary.*"

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    tuple val(sample_id), val('megahit'), path("assembly/megahit/${sample_id}.megahit.contigs.fa"), path("metrics/${sample_id}.megahit.assembly_summary.tsv"), path("metrics/${sample_id}.megahit.assembly_summary.json"), emit: assembly

    script:
    """
    mkdir -p assembly/megahit metrics
    rm -rf megahit_run

    if [[ ! -s ${read1.inspect()} || ! -s ${read2.inspect()} ]]; then
      : > "assembly/megahit/${sample_id}.megahit.contigs.fa"
    else
      set +e
      megahit \\
        -1 ${read1.inspect()} \\
        -2 ${read2.inspect()} \\
        -o megahit_run \\
        -t ${task.cpus}
      exit_code=\$?
      set -e
      if [[ \$exit_code -ne 0 ]]; then
        echo "MEGAHIT failed for ${sample_id} with exit code \$exit_code" >&2
        exit \$exit_code
      elif [[ -s megahit_run/final.contigs.fa ]]; then
        cp megahit_run/final.contigs.fa "assembly/megahit/${sample_id}.megahit.contigs.fa"
      else
        : > "assembly/megahit/${sample_id}.megahit.contigs.fa"
      fi
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/summarize_assembly_fasta.py \\
      ${sample_id.inspect()} \\
      megahit \\
      "assembly/megahit/${sample_id}.megahit.contigs.fa" \\
      ${"${params.taxonomy_assembly_assembly_dir}/megahit/${sample_id}.megahit.contigs.fa".inspect()} \\
      --summary-json "metrics/${sample_id}.megahit.assembly_summary.json" \\
      --summary-tsv "metrics/${sample_id}.megahit.assembly_summary.tsv"
    """
}
