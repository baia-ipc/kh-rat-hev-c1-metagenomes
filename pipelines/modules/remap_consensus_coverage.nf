/*
 * Remap trimmed reads to one draft and summarize consensus coverage.
 *
 * Method:
 * - maps trimmed reads back to the sample-specific draft
 * - polishes the draft with Pilon to correct base/indel assembly errors
 *   (including frame-disrupting indels at the contig tips), then re-maps the
 *   reads to the polished sequence and N-masks positions below the minimum
 *   depth so the published consensus keeps full length without low-confidence ends
 * - summarizes reference-wide breadth/depth plus draft-remap QC metrics for candidate comparison
 *
 * Usage:
 *   Import `REMAP_CONSENSUS_COVERAGE` after one draft reference has been built
 *   for each assembler candidate.
 *
 */
process REMAP_CONSENSUS_COVERAGE {
    label 'taxonomy_assembly_tool'
    memory '40 GB'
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
    mkdir -p remap/${assembler} coverage/${assembler} metrics pilon

    bam_path="remap/${assembler}/${sample_id}.${assembler}.sorted.bam"
    depth_path="coverage/${assembler}/${sample_id}.${assembler}.depth.tsv"
    coverage_path="coverage/${assembler}/${sample_id}.${assembler}.coverage.tsv"
    consensus_path="remap/${assembler}/${sample_id}.${assembler}.consensus.fasta"
    changes_path="remap/${assembler}/${sample_id}.${assembler}.pilon.changes"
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

      # Map reads to the raw draft; this alignment is Pilon's input.
      bwa index draft.fa
      bwa mem -t ${task.cpus} draft.fa ${trimmed_read1.inspect()} ${trimmed_read2.inspect()} | \\
        samtools sort -o draft.sorted.bam
      samtools index draft.sorted.bam

      # Polish the draft with Pilon to correct base/indel assembly errors,
      # including the frame-disrupting indels at the contig tips that GenBank flags.
      pilon -Xmx${params.taxonomy_assembly_pilon_mem} \\
        --genome draft.fa \\
        --frags draft.sorted.bam \\
        --fix ${params.taxonomy_assembly_pilon_fix} \\
        --mindepth ${params.taxonomy_assembly_pilon_mindepth} \\
        --changes \\
        --outdir pilon \\
        --output ${sample_id}.${assembler}.pilon
      # Pilon appends a "pilon" tag to sequence names (joined with the name's
      # existing separator, e.g. "|pilon"); restore the original draft names.
      sed -E '/^>/s/[_|]pilon\$//' pilon/${sample_id}.${assembler}.pilon.fasta > consensus.unmasked.fa
      cp pilon/${sample_id}.${assembler}.pilon.changes "\$changes_path"

      # Re-map reads to the polished sequence so depth and N-masking use
      # coordinates that match the final consensus (Pilon indels shift positions).
      bwa index consensus.unmasked.fa
      bwa mem -t ${task.cpus} consensus.unmasked.fa ${trimmed_read1.inspect()} ${trimmed_read2.inspect()} | \\
        samtools sort -o "\$bam_path"
      samtools index "\$bam_path"
      samtools depth -a "\$bam_path" > "\$depth_path"
      samtools coverage "\$bam_path" > "\$coverage_path"
      awk -v OFS='\\t' -v min_depth=${params.taxonomy_assembly_consensus_min_depth.inspect()} '{ if (\$3 < min_depth) print \$1, \$2-1, \$2 }' "\$depth_path" > "\$lowdepth_bed"

      # N-mask positions below the minimum depth: keep full length but flag
      # the bases the read data cannot confidently support.
      bedtools maskfasta -fi consensus.unmasked.fa -bed "\$lowdepth_bed" -fo "\$consensus_path"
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
