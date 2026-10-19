/*
 * Remap trimmed reads to one draft and summarize consensus coverage.
 *
 * Method:
 * - maps trimmed reads back to the sample-specific draft
 * - calls variants and emits a depth-masked consensus
 * - summarizes reference-wide breadth/depth plus draft-remap QC metrics for candidate comparison
 *
 * Usage:
 *   Import `REMAP_CONSENSUS_COVERAGE` after one draft reference has been built
 *   for each assembler candidate.
 *
 */
process REMAP_CONSENSUS_COVERAGE {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_remap_dir}", mode: 'copy', overwrite: true, pattern: "remap/**", saveAs: { file -> file.replace('remap/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_coverage_dir}", mode: 'copy', overwrite: true, pattern: "coverage/**", saveAs: { file -> file.replace('coverage/', '') }
    publishDir "${launchDir}/${params.taxonomy_assembly_metrics_dir}", mode: 'copy', overwrite: true, pattern: "metrics/*.remap_summary.*"

    input:
    tuple val(sample_id), val(assembler), path(draft_fasta), path(draft_summary_tsv), path(draft_summary_json), path(trimmed_read1), path(trimmed_read2)

    output:
    tuple val(sample_id), val(assembler), path("metrics/${sample_id}.${assembler}.remap_summary.tsv"), path("metrics/${sample_id}.${assembler}.remap_summary.json"), emit: remap_summary
    tuple val(sample_id), val(assembler), path("remap/${assembler}/${sample_id}.${assembler}.consensus.fasta"), emit: consensus
    tuple val(sample_id), val(assembler), path("coverage/${assembler}/${sample_id}.${assembler}.coverage.tsv"), emit: coverage_tsv

    script:
    """
    mkdir -p remap/${assembler} coverage/${assembler} metrics

    bam_path="remap/${assembler}/${sample_id}.${assembler}.sorted.bam"
    depth_path="coverage/${assembler}/${sample_id}.${assembler}.depth.tsv"
    coverage_path="coverage/${assembler}/${sample_id}.${assembler}.coverage.tsv"
    consensus_path="remap/${assembler}/${sample_id}.${assembler}.consensus.fasta"
    lowdepth_bed="coverage/${assembler}/${sample_id}.${assembler}.lowdepth.bed"

    export DRAFT_SUMMARY_JSON=${draft_summary_json.inspect()}

    draft_status=\$(python3 - <<'PY'
import json
import os
from pathlib import Path
print(json.loads(Path(os.environ["DRAFT_SUMMARY_JSON"]).read_text(encoding="utf-8"))["status"])
PY
    )

    if [[ "\$draft_status" == "ok" && -s ${draft_fasta.inspect()} ]]; then
      cp ${draft_fasta.inspect()} draft.fa
      bwa index draft.fa
      bwa mem -t ${task.cpus} draft.fa ${trimmed_read1.inspect()} ${trimmed_read2.inspect()} | \\
        samtools sort -o "\$bam_path"
      samtools index "\$bam_path"
      samtools depth -a "\$bam_path" > "\$depth_path"
      samtools coverage "\$bam_path" > "\$coverage_path"
      awk -v OFS='\\t' -v min_depth=${params.taxonomy_assembly_consensus_min_depth.inspect()} '{ if (\$3 < min_depth) print \$1, \$2-1, \$2 }' "\$depth_path" > "\$lowdepth_bed"
      bcftools mpileup -Ou -f draft.fa "\$bam_path" | bcftools call -mv -Oz -o variants.vcf.gz
      bcftools index variants.vcf.gz
      bcftools consensus -f draft.fa -m "\$lowdepth_bed" variants.vcf.gz > "\$consensus_path"
    else
      : > "\$depth_path"
      printf 'rname\\tstartpos\\tendpos\\tnumreads\\tcovbases\\tcoverage\\tmeandepth\\tmeanbaseq\\tmeanmapq\\n' > "\$coverage_path"
      : > "\$consensus_path"
      : > "\$bam_path"
    fi

    python3 ${projectDir}/../scripts/taxonomy_assembly/summarize_remap_metrics.py \\
      ${sample_id.inspect()} \\
      ${assembler.inspect()} \\
      "\$DRAFT_SUMMARY_JSON" \\
      "\$depth_path" \\
      "\$coverage_path" \\
      "\$consensus_path" \\
      ${"${params.taxonomy_assembly_remap_dir}/${assembler}/${sample_id}.${assembler}.consensus.fasta".inspect()} \\
      ${"${params.taxonomy_assembly_remap_dir}/${assembler}/${sample_id}.${assembler}.sorted.bam".inspect()} \\
      ${"${params.taxonomy_assembly_coverage_dir}/${assembler}/${sample_id}.${assembler}.depth.tsv".inspect()} \\
      ${"${params.taxonomy_assembly_coverage_dir}/${assembler}/${sample_id}.${assembler}.coverage.tsv".inspect()} \\
      --summary-json "metrics/${sample_id}.${assembler}.remap_summary.json" \\
      --summary-tsv "metrics/${sample_id}.${assembler}.remap_summary.tsv"
    """
}
