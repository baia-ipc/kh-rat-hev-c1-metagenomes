/*
 * Render a MultiQC report for phylogenetic analysis.
 *
 * Method:
 * - stages the configured MultiQC inputs into one working directory
 * - runs MultiQC with the provided configuration
 * - emits the rendered report and MultiQC data directory
 *
 * Usage:
 *   Import `RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT` into phylogenetic workflow.
 *
 */
process RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT {
    tag "multiqc"
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.multiqc_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_multiqc_outs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/${params.phylogenetic_analysis_multiqc_results_dir}", mode: 'copy', pattern: "${report_name}", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)
    val(multiqc_outs_dir)
    val(multiqc_results_dir)
    val(report_name)

    output:
    path("${report_name}"), emit: report_html
    path("*.multiqc_data"), emit: report_data

    script:
    """
    multiqc --force \\
      --filename "${report_name}" \\
      --config "${multiqc_config}" \\
      --outdir . \\
      .

    python3 - "${report_name}" "phylogenetic_tree.svg" <<'PY'
    import base64
    from pathlib import Path
    import sys

    report_path = Path(sys.argv[1])
    svg_path = Path(sys.argv[2])

    if report_path.exists() and svg_path.exists():
        html = report_path.read_text(encoding="utf-8")
        svg_b64 = base64.b64encode(svg_path.read_bytes()).decode("ascii")
        html = html.replace('src="phylogenetic_tree.svg"',
                           f'src="data:image/svg+xml;base64,{svg_b64}"', 1)
        report_path.write_text(html, encoding="utf-8")
    PY
    """
}
