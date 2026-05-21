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
    path(metadata_tsv, stageAs: 'tree_metadata.tsv')

    output:
    path('combined_sequences.fasta'), emit: combined_fasta

    script:
    """
    python3 - <<'PYTHON'
import csv
from pathlib import Path

# Start with consensus sequences
with open("combined_sequences.fasta", "w") as out:
    with open("${consensus_fasta}") as f:
        out.write(f.read())

    # Load metadata from TSV file
    ref_dir = Path("${reference_dir}")
    metadata_file = Path("${metadata_tsv}")

    metadata = {}
    if metadata_file.exists():
        with open(metadata_file) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                accession = row['accession']
                country = row['country']
                host_species = row['host_species']
                year = row['year']
                genotype = row['genotype']

                # Map scientific names to common names
                host_map = {
                    "Homo sapiens": "Human",
                    "Rattus rattus": "R.rattus",
                    "Rattus norvegicus": "R.norvegicus",
                    "Rattus exulans": "R.exulans"
                }
                host_name = host_map.get(host_species, host_species)

                # Create reference_id in format: accession/country/host_name/year/genotype
                ref_id = f"{accession}/{country}/{host_name}/{year}/{genotype}"
                metadata[accession] = ref_id
    else:
        print(f"Warning: Metadata file not found at {metadata_file}", file=__import__('sys').stderr)

    # Append all tree reference sequences with reformatted headers
    for ref_file in sorted(ref_dir.glob("*.fasta")):
        with open(ref_file) as f:
            for line in f:
                if line.startswith(">"):
                    # Extract accession from header (before first space or .1)
                    header = line.strip()[1:]  # Remove '>'
                    accession = header.split()[0].split('.')[0]
                    # Use formatted reference_id if available, otherwise use accession
                    new_id = metadata.get(accession, accession)
                    out.write(">" + new_id + chr(10))
                else:
                    out.write(line)
PYTHON
    """
}
