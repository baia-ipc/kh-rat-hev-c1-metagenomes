/*
 * Run trimAl alignment trimming with automated parameter selection.
 *
 * Method:
 * - trims aligned sequences using trimAl automated mode
 * - removes poorly aligned columns and divergent regions
 * - emits trimmed FASTA and trimming statistics
 *
 * Usage:
 *   Import `RUN_TRIMAL_TRIMMING` to trim alignment.
 *
 */
process RUN_TRIMAL_TRIMMING {
    label 'phylogenetic_analysis'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_trimming_dir}", mode: 'copy', overwrite: true

    input:
    path(aligned_fasta)

    output:
    path('trimmed_aligned.fasta'), emit: trimmed_fasta
    path('trimAl_statistics.tsv'), emit: trimming_stats

    script:
    """
    trimal -in ${aligned_fasta} \\
        -out trimmed_aligned.fasta \\
        -automated1 \\
        -colnumbering > trimAl_log.txt 2>&1

    # Extract trimming statistics
    python3 << 'EOF'
import pathlib
import re

log_path = pathlib.Path('trimAl_log.txt')
if log_path.exists():
    log_text = log_path.read_text()
    stats = {}

    # Extract alignment length info
    if 'Alignment length:' in log_text:
        match = re.search(r'Alignment length:\\s+(\\d+)', log_text)
        if match:
            stats['original_length'] = match.group(1)

    # Write statistics
    stats_path = pathlib.Path('trimAl_statistics.tsv')
    with stats_path.open('w') as f:
        f.write('Metric\\tValue\\n')
        for key, val in stats.items():
            f.write(f'{key}\\t{val}\\n')
else:
    # Create empty stats file
    pathlib.Path('trimAl_statistics.tsv').write_text('Metric\\tValue\\n')
EOF
    """
}
