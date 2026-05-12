/*
 * Prepare MultiQC input files for phylogenetic analysis.
 *
 * Method:
 * - copies methods and diagram files as HTML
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

    output:
    path('phylogenetic_analysis.methods.html'), emit: methods_html
    path('phylogenetic_analysis.diagram.html'), emit: diagram_html
    path('phylogenetic_analysis.locations.tsv'), emit: locations_tsv
    path('phylogenetic_analysis.software_versions.tsv'), emit: software_versions_tsv

    script:
    """
    # Copy methods as simple HTML
    cat ${methods_file} > methods_content.txt
    echo '<pre>' > phylogenetic_analysis.methods.html
    cat methods_content.txt >> phylogenetic_analysis.methods.html
    echo '</pre>' >> phylogenetic_analysis.methods.html

    # Copy diagram as HTML
    cat > phylogenetic_analysis.diagram.html << 'EOF'
<div class="multiqc-section">
<h3>Phylogenetic Analysis Workflow</h3>
EOF
    cat ${diagram_file} >> phylogenetic_analysis.diagram.html
    echo '</div>' >> phylogenetic_analysis.diagram.html

    # Create locations table
    cat > phylogenetic_analysis.locations.tsv << 'EOF'
Output Type	Location
Filtered Consensus	outs/2_phylogenetic_analysis/1_filtering/filtered_consensus.fasta
Alignment	outs/2_phylogenetic_analysis/2_alignment/mafft_aligned.fasta
Trimmed Alignment	outs/2_phylogenetic_analysis/3_trimming/trimmed_aligned.fasta
Phylogenetic Tree (Newick)	outs/2_phylogenetic_analysis/4_tree_inference/tree.treefile
Phylogenetic Tree (Nexus)	outs/2_phylogenetic_analysis/4_tree_inference/tree.nexus
Tree Statistics	outs/2_phylogenetic_analysis/4_tree_inference/tree_statistics.tsv
EOF

    # Create software versions table
    cat > phylogenetic_analysis.software_versions.tsv << 'EOF'
Software	Version
MAFFT	7.481
trimAl	1.4.1
IQ-TREE	2.2.0
EOF
    """
}
