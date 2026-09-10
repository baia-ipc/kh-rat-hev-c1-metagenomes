/*
 * Trim one gene's alignment with trimAl.
 *
 * Method:
 * - trims with the configured mode (automated1 by default, as for the genome)
 * - records how many columns survived
 *
 * `automated1` derives its threshold from the alignment's own gap distribution,
 * which suits a genome-length alignment; on a short gene it can remove a large
 * share of the columns. The retained fraction is therefore written to the stats
 * file and logged, so a gene that lost most of its sites is visible rather than
 * quietly producing a weakly supported tree.
 *
 * Usage:
 *   Import `RUN_GENE_TRIMAL_TRIMMING` and feed it a (gene, aligned fasta) channel.
 *
 */
process RUN_GENE_TRIMAL_TRIMMING {
    tag "${gene}"
    label 'genes_tree_light'
    conda "${projectDir}/../${params.genes_tree_env}"
    publishDir "${launchDir}/${output_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(gene), path(aligned_fasta)
    val(trimal_mode)
    val(output_dir)

    output:
    tuple val(gene), path("${gene}.trimmed.fasta"), emit: trimmed_fasta
    path("${gene}.trimAl_statistics.tsv"), emit: trimming_stats

    script:
    def trimal_flag = trimal_mode.startsWith('gt:') ? "-gt ${trimal_mode.substring(3)}" : "-${trimal_mode}"
    """
    trimal -in ${aligned_fasta} \\
        -out ${gene}.trimmed.fasta \\
        ${trimal_flag} \\
        -colnumbering > ${gene}.trimAl_log.txt 2>&1

    python3 << 'EOF'
import pathlib


# Column count of an aligned FASTA, taken from its first record.
def alignment_width(path):
    width, started = 0, False
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith('>'):
            if started:
                break
            started = True
        elif started:
            width += len(line.strip())
    return width


aligned = alignment_width('${aligned_fasta}')
trimmed = alignment_width('${gene}.trimmed.fasta')
retained = (trimmed / aligned * 100) if aligned else 0.0

stats = {
    'gene': '${gene}',
    'trimal_mode': '${trimal_mode}',
    'aligned_sites': aligned,
    'trimmed_sites': trimmed,
    'retained_pct': f'{retained:.1f}',
    'removed_sites': aligned - trimmed,
}
with pathlib.Path('${gene}.trimAl_statistics.tsv').open('w') as handle:
    handle.write('Metric\\tValue\\n')
    for key, value in stats.items():
        handle.write(f'{key}\\t{value}\\n')

print(f'${gene}: {aligned} -> {trimmed} columns ({retained:.1f}% retained)')
EOF
    """
}
