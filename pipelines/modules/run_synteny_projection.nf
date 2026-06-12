/*
 * Project reference feature coordinates onto each consensus via minimap2.
 *
 * Method:
 * - aligns the reference FASTA to the consensus with minimap2 -x asm20 --cs
 * - projects each reference feature's coordinates onto consensus space
 * - emits per-feature projection and a per-sample structural-status row
 * - optionally produces a per-sample dotplot via nucmer + mummerplot
 *
 * Usage:
 *   Import `RUN_SYNTENY_PROJECTION` once per consensus.
 *
 */
process RUN_SYNTENY_PROJECTION {
    tag { "${sample_id}:${assembler}" }
    label 'polishing_and_annotation_light'
    conda "${projectDir}/../${params.polishing_and_annotation_env}"
    publishDir "${launchDir}/${params.polishing_and_annotation_synteny_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta)
    path(reference_fasta)
    path(reference_features_tsv)

    output:
    tuple val(sample_id), val(assembler),
          path("${sample_id}.${assembler}.synteny.paf"),
          path("${sample_id}.${assembler}.synteny.features.tsv"),
          path("${sample_id}.${assembler}.synteny.sample.tsv"),
          emit: synteny_result
    path("${sample_id}.${assembler}.synteny.features.tsv"), emit: feature_summary
    path("${sample_id}.${assembler}.synteny.sample.tsv"), emit: sample_summary
    path("${sample_id}.${assembler}.dotplot.png"), emit: dotplot, optional: true

    script:
    def emitDotplot = params.polishing_and_annotation_emit_dotplots ? '1' : '0'
    """
    set -euo pipefail

    # Reference is the QUERY so qname/qstart/qend in the PAF are reference coords,
    # tname/tstart/tend are consensus coords. project_synteny.py relies on this layout.
    minimap2 -x asm20 --cs ${consensus_fasta} ${reference_fasta} \\
      > ${sample_id}.${assembler}.synteny.paf

    python3 ${projectDir}/../scripts/annotation/project_synteny.py \\
      --sample ${sample_id.inspect()} \\
      --assembler ${assembler.inspect()} \\
      --paf ${sample_id}.${assembler}.synteny.paf \\
      --reference-features ${reference_features_tsv} \\
      --consensus-fasta ${consensus_fasta} \\
      --feature-summary-tsv ${sample_id}.${assembler}.synteny.features.tsv \\
      --sample-summary-tsv ${sample_id}.${assembler}.synteny.sample.tsv \\
      --min-block-identity ${params.polishing_and_annotation_synteny_min_block_identity} \\
      --min-feature-cov ${params.polishing_and_annotation_synteny_min_feature_cov}

    if [[ "${emitDotplot}" == "1" ]]; then
      mkdir -p dotplot_tmp
      pushd dotplot_tmp >/dev/null
      nucmer --maxmatch -p dotplot ../${reference_fasta} ../${consensus_fasta}
      mummerplot --png --filter --layout --large --prefix=dotplot dotplot.delta \\
        || true
      if [[ -s dotplot.png ]]; then
        mv dotplot.png ../${sample_id}.${assembler}.dotplot.png
      fi
      popd >/dev/null
      rm -rf dotplot_tmp
    fi
    """
}
