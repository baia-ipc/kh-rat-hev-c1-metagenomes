/*
 * Combine filtered consensus and tree reference sequences.
 *
 * Method:
 * - concatenates filtered consensus FASTA with all tree reference FASTA files
 * - emits single combined FASTA for alignment
 *
 * Usage:
 *   Import `COMBINE_SEQUENCES_FOR_ALIGNMENT` to merge consensus and references.
 *
 */
process COMBINE_SEQUENCES_FOR_ALIGNMENT {
    label 'phylogenetic_light'
    conda "${projectDir}/../${params.phylogenetic_analysis_env}"
    publishDir "${launchDir}/${params.phylogenetic_analysis_combine_dir}", mode: 'copy', overwrite: true

    input:
    path(consensus_fasta)
    path(reference_dir)

    output:
    path('combined_sequences.fasta'), emit: combined_fasta

    script:
    def treeRefMetadata = params.phylogenetic_analysis_tree_ref_metadata
    """
    # Start with consensus sequences (keep original names)
    cat ${consensus_fasta} > combined_sequences.fasta

    # Create mapping of accession -> reference_id from tree ref metadata
    python3 << 'PYTHON_EOF'
import csv
import os

# Build accession to reference_id mapping
mapping = {}
if "${treeRefMetadata}" and "${treeRefMetadata}" != "None":
    try:
        with open("${treeRefMetadata}", 'r') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                if row.get('reference_id') and row.get('accession'):
                    acc = row['accession'].strip()
                    ref_id = row['reference_id'].strip()
                    mapping[acc] = ref_id
    except Exception as e:
        print(f"Warning: Could not read metadata: {e}", file=__import__('sys').stderr)

# Process each reference FASTA file and rename sequences
for root, dirs, files in os.walk("${reference_dir}"):
    for ref_file in sorted(files):
        if ref_file.endswith('.fasta') or ref_file.endswith('.fa'):
            filepath = os.path.join(root, ref_file)
            accession = os.path.splitext(ref_file)[0]
            seq_id = mapping.get(accession, accession)

            with open(filepath, 'r') as f_in:
                for line in f_in:
                    if line.startswith('>'):
                        print(f'>{seq_id}')
                    else:
                        print(line, end='')
PYTHON_EOF
    >> combined_sequences.fasta
    """
}
