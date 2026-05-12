/*
 * Prepare MultiQC input files for phylogenetic analysis.
 *
 * Method:
 * - generates HTML versions of methods and workflow diagram
 * - creates output locations and software versions tables
 * - emits files for MultiQC report generation
 *
 * Usage:
 *   Import `PREPARE_PHYLOGENETIC_ANALYSIS_MULTIQC_INPUTS` to prepare report inputs.
 *
 */
process PREPARE_PHYLOGENETIC_ANALYSIS_MULTIQC_INPUTS {
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_multiqc_inputs_dir}", mode: 'copy', overwrite: true

    input:
    path(methods_file)
    path(diagram_file)
    path(consensus_selection_tsv)
    path(alignment_fasta)
    path(trimming_stats_tsv)
    path(tree_stats_tsv)

    output:
    path('methods.html'), emit: methods_html
    path('diagram.html'), emit: diagram_html
    path('locations.tsv'), emit: locations_tsv
    path('software_versions.tsv'), emit: software_versions_tsv

    script:
    """
    # Convert methods markdown to HTML
    python3 << 'EOF'
import pathlib

methods_path = pathlib.Path('${methods_file}')
html_path = pathlib.Path('methods.html')

methods_text = methods_path.read_text() if methods_path.exists() else "No methods file found."

html_content = f"""<div class="multiqc-section">
<h3>Methods</h3>
<pre>{methods_text}</pre>
</div>"""

html_path.write_text(html_content)
EOF

    # Convert SVG diagram to HTML
    python3 << 'EOF'
import pathlib

diagram_path = pathlib.Path('${diagram_file}')
html_path = pathlib.Path('diagram.html')

if diagram_path.exists():
    svg_content = diagram_path.read_text()
    html_content = f"""<div class="multiqc-section">
<h3>Workflow Diagram</h3>
{svg_content}
</div>"""
else:
    html_content = '<div class="multiqc-section"><h3>Workflow Diagram</h3><p>No diagram file found.</p></div>'

html_path.write_text(html_content)
EOF

    # Create locations table
    python3 << 'EOF'
import pathlib

locations = [
    ['Output Type', 'Location'],
    ['Filtered Consensus', '${params.phylogenetic_analysis_filtering_dir}/filtered_consensus.fasta'],
    ['Alignment', '${params.phylogenetic_analysis_alignment_dir}/mafft_aligned.fasta'],
    ['Trimmed Alignment', '${params.phylogenetic_analysis_trimming_dir}/trimmed_aligned.fasta'],
    ['Phylogenetic Tree (Newick)', '${params.phylogenetic_analysis_tree_dir}/tree.treefile'],
    ['Phylogenetic Tree (Nexus)', '${params.phylogenetic_analysis_tree_dir}/tree.nexus'],
    ['Tree Model Info', '${params.phylogenetic_analysis_tree_dir}/tree.iqtree'],
]

locations_path = pathlib.Path('locations.tsv')
with locations_path.open('w') as f:
    for row in locations:
        f.write('\\t'.join(row) + '\\n')
EOF

    # Create software versions table
    python3 << 'EOF'
import pathlib
import subprocess
import re

versions = {}

# Get mafft version
try:
    result = subprocess.run(['mafft', '--version'], capture_output=True, text=True, timeout=5)
    output = result.stderr or result.stdout
    if 'v' in output:
        match = re.search(r'v(\\d+\\.\\d+)', output)
        if match:
            versions['mafft'] = match.group(1)
except:
    pass

# Get trimal version
try:
    result = subprocess.run(['trimal', '-h'], capture_output=True, text=True, timeout=5)
    output = result.stdout or result.stderr
    if 'trimal v' in output:
        match = re.search(r'trimal v(\\d+\\.\\d+)', output)
        if match:
            versions['trimAl'] = match.group(1)
except:
    pass

# Get iqtree version
try:
    result = subprocess.run(['iqtree2', '-version'], capture_output=True, text=True, timeout=5)
    output = result.stdout
    if 'IQ-TREE' in output:
        match = re.search(r'IQ-TREE ([\\d.]+)', output)
        if match:
            versions['IQ-TREE'] = match.group(1)
except:
    pass

# Write versions
versions_path = pathlib.Path('software_versions.tsv')
with versions_path.open('w') as f:
    f.write('Software\\tVersion\\n')
    for software, version in sorted(versions.items()):
        f.write(f'{software}\\t{version}\\n')
EOF
    """
}
