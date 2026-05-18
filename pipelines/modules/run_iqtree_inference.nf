/*
 * Run IQ-TREE phylogenetic inference with model selection.
 *
 * Method:
 * - infers phylogenetic tree using IQ-TREE with automatic model selection (MFP)
 * - computes 1000 ultrafast bootstrap replicates for branch support
 * - computes 1000 SH-aLRT test replicates for alternative test
 * - emits tree files in multiple formats, model selection details, and statistics
 *
 * Usage:
 *   Import `RUN_IQTREE_INFERENCE` to build phylogenetic tree.
 *
 */
process RUN_IQTREE_INFERENCE {
    label 'phylogenetic_tree'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_tree_dir}", mode: 'copy', overwrite: true

    input:
    path(trimmed_fasta)

    output:
    path('tree.treefile'), emit: tree_newick
    path('tree.splits.nex'), emit: tree_nexus
    path('tree.contree'), emit: contree
    path('tree.iqtree'), emit: model_info
    path('tree.log'), emit: log
    path('tree_statistics.tsv'), emit: tree_stats

    script:
    """
    iqtree -s ${trimmed_fasta} \\
        -pre tree \\
        -m MFP \\
        -bb 1000 \\
        -alrt 1000 \\
        -o C4 \\
        -T AUTO \\
        -nt AUTO

    # Extract tree statistics
    python3 << 'EOF'
import pathlib
import re

iqtree_path = pathlib.Path('tree.iqtree')
if iqtree_path.exists():
    iqtree_text = iqtree_path.read_text()
    stats = {}

    # Extract best model
    model_match = re.search(r'Best model according to BIC: (.+?)\\n', iqtree_text)
    if model_match:
        stats['best_model'] = model_match.group(1).strip()

    # Extract log-likelihood
    ll_match = re.search(r'Log-likelihood of the tree: (.+?)\\n', iqtree_text)
    if ll_match:
        stats['log_likelihood'] = ll_match.group(1).strip()

    # Extract AIC
    aic_match = re.search(r'Akaike information criterion \\(AIC\\): (.+?)\\n', iqtree_text)
    if aic_match:
        stats['aic'] = aic_match.group(1).strip()

    # Extract BIC
    bic_match = re.search(r'Bayesian information criterion \\(BIC\\): (.+?)\\n', iqtree_text)
    if bic_match:
        stats['bic'] = bic_match.group(1).strip()

    # Write statistics
    stats_path = pathlib.Path('tree_statistics.tsv')
    with stats_path.open('w') as f:
        f.write('Metric\\tValue\\n')
        for key, val in stats.items():
            f.write(f'{key}\\t{val}\\n')
else:
    # Create empty stats file
    pathlib.Path('tree_statistics.tsv').write_text('Metric\\tValue\\n')
EOF
    """
}
