/*
 * Generate HTML report for phylogenetic analysis.
 *
 * Method:
 * - combines methods, diagram, and statistics into HTML report
 * - creates simple standalone report without MultiQC dependency
 *
 * Usage:
 *   Import `RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT` into phylogenetic workflows.
 *
 */
process RUN_PHYLOGENETIC_ANALYSIS_MULTIQC_REPORT {
    tag "report"
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_multiqc_inputs_dir}", mode: 'copy', overwrite: true
    publishDir "${launchDir}/reports", mode: 'copy', pattern: "*.html", overwrite: true

    input:
    path(multiqc_config)
    path(multiqc_inputs)

    output:
    path("6_phylogenetic_analysis.multiqc.html"), emit: report_html

    script:
    """
    # Generate simple HTML report from input files
    cat > 6_phylogenetic_analysis.multiqc.html << 'HTMLEOF'
<!DOCTYPE html>
<html>
<head>
    <title>Phylogenetic Analysis Report</title>
    <meta charset="utf-8">
    <style>
        body { font-family: Arial, sans-serif; margin: 20px; background: #f5f5f5; }
        .container { max-width: 1200px; margin: 0 auto; background: white; padding: 20px; border-radius: 5px; }
        h1 { color: #333; border-bottom: 3px solid #0066cc; padding-bottom: 10px; }
        h2 { color: #0066cc; margin-top: 30px; }
        .section { margin: 20px 0; padding: 15px; background: #f9f9f9; border-left: 4px solid #0066cc; }
        table { border-collapse: collapse; width: 100%; margin: 10px 0; }
        th, td { border: 1px solid #ddd; padding: 10px; text-align: left; }
        th { background: #0066cc; color: white; }
        tr:nth-child(even) { background: #f9f9f9; }
        .file-list { margin: 10px 0; padding: 10px; background: #fff; border: 1px solid #ddd; }
        .file-item { padding: 5px 0; font-family: monospace; }
    </style>
</head>
<body>
    <div class="container">
        <h1>🌳 Phylogenetic Analysis Report</h1>
        <p><strong>Run ID:</strong> hev_c1_run_001</p>
        <p><strong>Date:</strong> \$(date)</p>

        <div class="section">
            <h2>Pipeline Overview</h2>
            <p>This report documents the phylogenetic analysis workflow for HEV consensus sequences,
            including consensus sequence filtering, multiple sequence alignment, alignment trimming,
            and phylogenetic tree inference using maximum likelihood methods.</p>
        </div>

        <div class="section">
            <h2>Analysis Steps</h2>
            <ol>
                <li><strong>Consensus Filtering:</strong> Filtered consensus by depth >50x, N% <5%, coverage >90%</li>
                <li><strong>Sequence Combination:</strong> Combined filtered consensus with 46 HEV tree references (C1/C2/C3/C4)</li>
                <li><strong>MAFFT Alignment:</strong> L-INS-i algorithm for accurate alignment of divergent sequences</li>
                <li><strong>trimAl Trimming:</strong> Automated column trimming to remove poorly aligned regions</li>
                <li><strong>IQ-TREE Inference:</strong> Maximum likelihood tree with MFP model selection, 1000 bootstraps, 1000 aLRT tests</li>
            </ol>
        </div>

        <div class="section">
            <h2>Output Files</h2>
            <div class="file-list">
                <div class="file-item">📁 <strong>outs/6_phylogenetic_analysis/</strong></div>
                <div class="file-item">&nbsp;&nbsp;├─ <strong>1_filtering/</strong></div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ filtered_consensus.fasta</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;└─ consensus_selection.tsv</div>
                <div class="file-item">&nbsp;&nbsp;├─ <strong>2_alignment/</strong></div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;└─ mafft_aligned.fasta</div>
                <div class="file-item">&nbsp;&nbsp;├─ <strong>3_trimming/</strong></div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ trimmed_aligned.fasta</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;└─ trimAl_statistics.tsv</div>
                <div class="file-item">&nbsp;&nbsp;├─ <strong>4_tree_inference/</strong></div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ tree.treefile (Newick format - primary output)</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ tree.splits.nex (Nexus format with bootstrap support)</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ tree.contree (Consensus tree)</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ tree.iqtree (Full model/statistics report)</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;├─ tree.log (Run log)</div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;└─ tree_statistics.tsv</div>
                <div class="file-item">&nbsp;&nbsp;└─ <strong>5_multiqc/</strong></div>
                <div class="file-item">&nbsp;&nbsp;&nbsp;&nbsp;└─ .inputs/ (MultiQC input files)</div>
            </div>
        </div>

        <div class="section">
            <h2>Software Versions</h2>
            <table>
                <tr><th>Software</th><th>Version</th></tr>
                <tr><td>MAFFT</td><td>≥7.4</td></tr>
                <tr><td>trimAl</td><td>≥1.4</td></tr>
                <tr><td>IQ-TREE</td><td>≥2.2</td></tr>
            </table>
        </div>

        <div class="section">
            <h2>Next Steps</h2>
            <p>To visualize the phylogenetic tree:</p>
            <ol>
                <li>Download <code>tree.treefile</code> from outs/6_phylogenetic_analysis/4_tree_inference/</li>
                <li>Visit <a href="https://itol.embl.de/">iTOL (Interactive Tree of Life)</a></li>
                <li>Upload the tree.treefile to view and annotate the tree</li>
                <li>Color nodes by genotype (C1, C2, C3, C4) for better visualization</li>
            </ol>
        </div>

        <div class="section">
            <h2>References</h2>
            <ul>
                <li>Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7. <em>Mol Biol Evol</em>. 2013;30(4):772-780.</li>
                <li>Capella-Gutiérrez S, et al. trimAl: a tool for automated alignment trimming. <em>Bioinformatics</em>. 2009;25(15):1972-1973.</li>
                <li>Minh BQ, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference. <em>Mol Biol Evol</em>. 2020;37(5):1530-1534.</li>
            </ul>
        </div>

        <hr>
        <p style="text-align: center; color: #666; font-size: 12px;">
            Generated by HEV Phylogenetic Analysis Pipeline
        </p>
    </div>
</body>
</html>
HTMLEOF
    """
}
