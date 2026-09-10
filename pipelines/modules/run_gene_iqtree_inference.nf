/*
 * Infer one gene's phylogeny with IQ-TREE.
 *
 * Method:
 * - selects a substitution model with ModelFinder (MFP), independently per gene
 * - computes ultrafast bootstrap branch support, so each node carries a single
 *   value that FigTree and iTOL can read without post-processing
 * - roots on the HEV-C4 references, matching the whole-genome phylogeny
 *
 * The outgroup is resolved from the tree reference metadata against the taxon
 * names present in this gene's alignment, so a gene whose C4 sequences dropped
 * out (an unannotated gene is left out of that gene's FASTA) is built unrooted
 * and reported, rather than rooted on whichever taxa happen to remain.
 *
 * Usage:
 *   Import `RUN_GENE_IQTREE_INFERENCE` and feed it a (gene, trimmed fasta) channel.
 *
 */
process RUN_GENE_IQTREE_INFERENCE {
    tag "${gene}"
    label 'genes_tree_inference'
    conda "${projectDir}/../${params.genes_tree_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(gene), path(trimmed_fasta)
    path(tree_ref_metadata)
    val(bootstrap_replicates)
    val(output_dir)

    output:
    tuple val(gene), path("${gene}.treefile"), emit: tree_newick
    path("${gene}.contree"), emit: contree
    path("${gene}.iqtree"), emit: model_info
    path("${gene}.log"), emit: log
    path("${gene}.tree_statistics.tsv"), emit: tree_stats

    script:
    """
    # Resolve the HEV-C4 outgroup taxa present in this gene's alignment.
    python3 << 'EXTRACT_C4'
import csv
import pathlib

c4_accessions = []
metadata_path = pathlib.Path('${tree_ref_metadata}')
if metadata_path.exists():
    with metadata_path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\\t'):
            if row.get('genotype') == 'hev-c4':
                c4_accessions.append(row.get('accession'))

outgroups = []
alignment_path = pathlib.Path('${trimmed_fasta}')
if alignment_path.exists():
    with alignment_path.open() as handle:
        for line in handle:
            if not line.startswith('>'):
                continue
            name = line[1:].split()[0]
            for accession in c4_accessions:
                if name.startswith(accession + '/'):
                    outgroups.append(name)
                    break

pathlib.Path('c4_outgroups.txt').write_text(','.join(outgroups))
EXTRACT_C4

    C4_OUTGROUPS=\$(cat c4_outgroups.txt)
    if [ -z "\$C4_OUTGROUPS" ]; then
        echo "${gene}: no HEV-C4 taxon in this alignment; building unrooted." >&2
        OUTGROUP_ARG=""
    else
        OUTGROUP_ARG="-o \$C4_OUTGROUPS"
    fi

    iqtree -s ${trimmed_fasta} \\
        -pre ${gene} \\
        -m MFP \\
        -bb ${bootstrap_replicates} \\
        \$OUTGROUP_ARG \\
        -T AUTO \\
        -nt AUTO

    python3 << 'EOF'
import pathlib
import re

report = pathlib.Path('${gene}.iqtree')
stats = {'gene': '${gene}', 'node_label': 'UFBoot'}
if report.exists():
    text = report.read_text()
    patterns = {
        'best_model': r'Best-fit model according to BIC:\\s*(\\S+)',
        'log_likelihood': r'Log-likelihood of the tree:\\s*(-?[\\d.]+)',
        'tree_length': r'Total tree length \\(sum of branch lengths\\):\\s*([\\d.]+)',
        'taxa': r'Input data:\\s*(\\d+) sequences',
        'sites': r'sequences with (\\d+) nucleotide sites',
        'constant_sites': r'Number of constant sites:\\s*(\\d+)',
        'informative_sites': r'Number of parsimony informative sites:\\s*(\\d+)',
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        if match:
            stats[key] = match.group(1)

outgroups = pathlib.Path('c4_outgroups.txt').read_text().strip()
stats['outgroups'] = outgroups if outgroups else 'none (unrooted)'

with pathlib.Path('${gene}.tree_statistics.tsv').open('w') as handle:
    handle.write('Metric\\tValue\\n')
    for key, value in stats.items():
        handle.write(f'{key}\\t{value}\\n')
EOF
    """
}
