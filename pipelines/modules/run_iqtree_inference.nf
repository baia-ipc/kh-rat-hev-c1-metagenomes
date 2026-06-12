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
    publishDir "${launchDir}/${params.phylogenetic_analysis_results_tree_dir}", mode: 'copy', overwrite: true

    input:
    path(trimmed_fasta)
    path(tree_ref_metadata)

    output:
    path('tree.treefile'), emit: tree_newick
    path('tree.splits.nex'), emit: tree_nexus
    path('tree.contree'), emit: contree
    path('tree.iqtree'), emit: model_info
    path('tree.log'), emit: log
    path('tree_statistics.tsv'), emit: tree_stats

    script:
    """
    # Extract HEV-C4 accessions from metadata and match to actual alignment sequence names
    python3 << 'EXTRACT_C4'
import pathlib
import csv

# Use the staged metadata file from Nextflow
metadata_path = pathlib.Path('${tree_ref_metadata}')
if not metadata_path.exists():
    # Fallback if the file wasn't staged with expected name
    import glob
    metadata_files = glob.glob('*accessions*.tsv') + glob.glob('*metadata*.tsv')
    if metadata_files:
        metadata_path = pathlib.Path(metadata_files[0])

# Get C4 accessions from metadata
c4_accessions = []
if metadata_path.exists():
    with metadata_path.open('r') as f:
        reader = csv.DictReader(f, delimiter='\\t')
        for row in reader:
            if row.get('genotype') == 'hev-c4':
                c4_accessions.append(row.get('accession'))

# Match C4 accessions to actual sequence names in alignment
c4_seqs = []
alignment_path = pathlib.Path('${trimmed_fasta}')
if alignment_path.exists():
    with alignment_path.open('r') as f:
        for line in f:
            if line.startswith('>'):
                seq_name = line[1:].split()[0]  # Get sequence name (first part of header)
                # Check if this sequence matches any C4 accession
                # Sequence name format: accession/country/host/year/genotype
                for accession in c4_accessions:
                    if seq_name.startswith(accession + '/'):
                        c4_seqs.append(seq_name)
                        break

# Write C4 sequence IDs (actual names from alignment)
pathlib.Path('c4_outgroups.txt').write_text(','.join(c4_seqs))
EXTRACT_C4

    # Build iqtree command with outgroup if C4 sequences found
    C4_OUTGROUPS=\$(cat c4_outgroups.txt)
    if [ -z "\$C4_OUTGROUPS" ]; then
        OUTGROUP_ARG=""
    else
        OUTGROUP_ARG="-o \$C4_OUTGROUPS"
    fi

    iqtree -s ${trimmed_fasta} \\
        -pre tree \\
        -m MFP \\
        -bb 1000 \\
        -alrt 1000 \\
        \$OUTGROUP_ARG \\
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
