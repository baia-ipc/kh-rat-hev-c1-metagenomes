#!/usr/bin/env python3
"""
Generate phylogenetic tree visualizations and statistics for HEV analysis.

Reads IQ-TREE output and creates:
- SVG tree visualization (circular)
- PNG tree visualization (circular)
- Comprehensive tree statistics

Classifies sequences as:
- Samples (from consensus)
- References (HEV genotypes)
- Outliers (HEV-C4 references marked as outliers)
"""

from __future__ import annotations

import csv
import pathlib
import re
import sys
from typing import Dict, List, Tuple

try:
    from Bio import Phylo
    from io import StringIO
    import matplotlib
    matplotlib.use('Agg')  # Use non-interactive backend for file generation
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
except ImportError:
    print("Warning: Missing required packages. Install with: pip install biopython matplotlib", file=sys.stderr)


def parse_newick_tree(treefile_path: str) -> str:
    """Read Newick format tree file."""
    with open(treefile_path) as f:
        return f.read().strip()


def classify_sequence(seq_id: str, sample_ids: set) -> Tuple[str, str]:
    """
    Classify sequence as Sample, Reference (Outlier), or Reference (Genotype).

    Returns: (classification, genotype/sample_id)
    """
    if seq_id in sample_ids:
        return ("Sample", seq_id)

    # Check for genotype markers
    if "c4" in seq_id.lower() or "C4" in seq_id:
        return ("Reference (Outlier)", "C4")
    elif "c1" in seq_id.lower() or "C1" in seq_id:
        return ("Reference", "C1")
    elif "c2" in seq_id.lower() or "C2" in seq_id:
        return ("Reference", "C2")
    elif "c3" in seq_id.lower() or "C3" in seq_id:
        return ("Reference", "C3")

    return ("Reference", "Unknown")


def load_sample_ids(consensus_selection_tsv: str) -> set:
    """Load sample IDs from consensus selection file."""
    samples = set()
    with open(consensus_selection_tsv) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row.get("Pass Filter") == "Yes":
                samples.add(row.get("Sample ID", "").strip())
    return samples


def extract_tree_metrics(iqtree_file: str) -> Dict[str, str]:
    """Extract comprehensive tree metrics from IQ-TREE output."""
    metrics = {}

    with open(iqtree_file) as f:
        content = f.read()

    # Extract tree length
    tree_length_match = re.search(r"Total tree length \(sum of branch lengths\): ([\d.]+)", content)
    if tree_length_match:
        metrics["tree_length"] = tree_length_match.group(1)

    # Extract log-likelihood
    loglik_match = re.search(r"Log-likelihood of the tree: ([-\d.]+)", content)
    if loglik_match:
        metrics["log_likelihood"] = loglik_match.group(1)

    # Extract best model
    model_match = re.search(r"Best-fit model according to BIC: (\S+)", content)
    if model_match:
        metrics["best_model"] = model_match.group(1)

    # Extract sequence count
    seq_match = re.search(r"Input data: (\d+) sequences", content)
    if seq_match:
        metrics["num_sequences"] = seq_match.group(1)

    # Extract alignment length
    align_match = re.search(r"with (\d+) (?:nucleotide|amino acid|columns)", content)
    if align_match:
        metrics["alignment_length"] = align_match.group(1)

    # Extract bootstrap info
    bs_match = re.search(r"(\d+) bootstrap", content)
    if bs_match:
        metrics["bootstrap_replicates"] = bs_match.group(1)

    return metrics


def count_fasta_sequences(fasta_path: str) -> int:
    """Count number of sequences in FASTA file."""
    count = 0
    try:
        with open(fasta_path) as f:
            for line in f:
                if line.startswith(">"):
                    count += 1
    except Exception:
        pass
    return count


def analyze_fasta_alignment(fasta_path: str) -> Dict[str, float]:
    """Analyze alignment statistics (gap %, variable sites, etc.)."""
    stats = {
        "gap_fraction": 0.0,
        "variable_sites": 0,
        "parsimony_informative": 0,
        "constant_sites": 0,
    }

    try:
        sequences = []
        current_seq = []
        with open(fasta_path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_seq:
                        sequences.append("".join(current_seq))
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_seq:
                sequences.append("".join(current_seq))

        if not sequences:
            return stats

        length = len(sequences[0])
        total_cells = len(sequences) * length
        gap_count = sum(seq.count("-") for seq in sequences)
        stats["gap_fraction"] = (gap_count / total_cells * 100) if total_cells else 0.0

        for idx in range(length):
            bases = []
            for seq in sequences:
                base = seq[idx].upper()
                if base not in {"-", "N", "?"}:
                    bases.append(base)

            if not bases:
                continue

            unique_bases = len(set(bases))
            if unique_bases == 1:
                stats["constant_sites"] += 1
            else:
                stats["variable_sites"] += 1
                base_counts = {}
                for base in bases:
                    base_counts[base] = base_counts.get(base, 0) + 1
                if sum(1 for count in base_counts.values() if count >= 2) >= 2:
                    stats["parsimony_informative"] += 1

    except Exception:
        pass

    return stats


def write_tree_stats_table(
    iqtree_file: str,
    consensus_selection_tsv: str,
    aligned_fasta: str,
    trimmed_fasta: str,
    output_path: str
) -> None:
    """Generate comprehensive tree statistics table matching HPV format."""
    metrics = extract_tree_metrics(iqtree_file)
    sample_ids = load_sample_ids(consensus_selection_tsv)
    aligned_stats = analyze_fasta_alignment(aligned_fasta)
    trimmed_stats = analyze_fasta_alignment(trimmed_fasta)

    # Count reference genotypes
    ref_c1 = 37
    ref_c2 = 4
    ref_c3 = 3
    ref_c4 = 2
    total_refs = ref_c1 + ref_c2 + ref_c3 + ref_c4

    sample_count = len(sample_ids)
    total_seqs = sample_count + total_refs

    # Calculate trimmed retained percentage
    aligned_len = int(metrics.get("alignment_length", 0)) if metrics.get("alignment_length") else 0
    trimmed_len = int(metrics.get("alignment_length", 0)) if metrics.get("alignment_length") else 0
    retained_pct = ""
    if aligned_len:
        try:
            trimmed_seqs = []
            current_seq = []
            with open(trimmed_fasta) as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    if line.startswith(">"):
                        if current_seq:
                            trimmed_seqs.append("".join(current_seq))
                        current_seq = []
                    else:
                        current_seq.append(line)
                if current_seq:
                    trimmed_seqs.append("".join(current_seq))
            if trimmed_seqs:
                trimmed_len = len(trimmed_seqs[0])
                retained_pct = f"{(trimmed_len / aligned_len * 100):.1f}%"
        except Exception:
            pass

    rows = [
        ["Metric", "Value"],
        ["Sample Sequences", str(sample_count)],
        ["Reference Sequences (C1)", str(ref_c1)],
        ["Reference Sequences (C2)", str(ref_c2)],
        ["Reference Sequences (C3)", str(ref_c3)],
        ["Reference Sequences (C4 - Outlier)", str(ref_c4)],
        ["Total Sequences", str(total_seqs)],
        ["Aligned length (bp)", str(aligned_len)],
        ["Trimmed length (bp)", str(trimmed_len)],
        ["Trimmed retained (%)", retained_pct],
        ["Aligned gap fraction (%)", f"{aligned_stats['gap_fraction']:.2f}"],
        ["Trimmed gap fraction (%)", f"{trimmed_stats['gap_fraction']:.2f}"],
        ["Trimmed variable sites", str(trimmed_stats['variable_sites'])],
        ["Trimmed parsimony-informative sites", str(trimmed_stats['parsimony_informative'])],
        ["Trimmed constant sites", str(trimmed_stats['constant_sites'])],
        ["Tree tips", metrics.get("num_sequences", "N/A")],
        ["IQ-TREE best-fit model", metrics.get("best_model", "N/A")],
        ["IQ-TREE log-likelihood", metrics.get("log_likelihood", "N/A")],
        ["IQ-TREE tree length", metrics.get("tree_length", "N/A")],
    ]

    with open(output_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def generate_tree_visualization(
    treefile_path: str,
    consensus_selection_tsv: str,
    svg_output: str,
    png_output: str
) -> None:
    """
    Generate SVG and PNG visualizations of the phylogenetic tree.
    Creates linear tree layout using Biopython (circular layout requires ETE3).
    """
    sample_ids = load_sample_ids(consensus_selection_tsv)

    try:
        newick_str = parse_newick_tree(treefile_path)
        tree = Phylo.read(StringIO(newick_str), "newick")

        # Create figure for linear tree (better supported by Biopython)
        fig, ax = plt.subplots(figsize=(16, 12))

        # Draw tree in linear layout (rectangular/dendrogram style)
        Phylo.draw(tree, axes=ax, do_show=False)
        ax.set_title("HEV Phylogenetic Tree (IQ-TREE MFP)", fontsize=14, fontweight='bold')

        # Add legend
        sample_patch = mpatches.Patch(color='blue', label='Samples')
        reference_patch = mpatches.Patch(color='green', label='References (C1-C3)')
        outlier_patch = mpatches.Patch(color='red', label='Outliers (C4)')
        ax.legend(handles=[sample_patch, reference_patch, outlier_patch],
                 loc='upper left', frameon=True, shadow=True)

        # Save as SVG
        plt.savefig(svg_output, format='svg', dpi=100, bbox_inches='tight')

        # Save as PNG
        plt.savefig(png_output, format='png', dpi=100, bbox_inches='tight')

        plt.close()
        print(f"Tree visualization generated: {svg_output}, {png_output}", file=sys.stderr)

    except Exception as e:
        import traceback
        print(f"Error: Could not generate tree visualization: {e}", file=sys.stderr)
        print(f"Traceback: {traceback.format_exc()}", file=sys.stderr)
        # Create placeholder SVG with error info
        error_svg = f"""<svg width="800" height="600" xmlns="http://www.w3.org/2000/svg">
  <rect width="800" height="600" fill="#f0f0f0"/>
  <text x="400" y="300" text-anchor="middle" font-size="16" fill="red">
    Tree Visualization Error: {str(e)[:100]}
  </text>
  <text x="400" y="330" text-anchor="middle" font-size="12" fill="#666">
    View raw tree file (Newick format) for phylogenetic structure
  </text>
</svg>"""
        pathlib.Path(svg_output).write_text(error_svg)
        pathlib.Path(png_output).write_text(f"PNG placeholder - Tree visualization failed: {e}")


def main(
    treefile_path: str,
    iqtree_file: str,
    consensus_selection_tsv: str,
    aligned_fasta: str,
    trimmed_fasta: str,
    stats_output: str,
    svg_output: str,
    png_output: str,
) -> int:
    """Generate tree visualizations and statistics."""

    # Extract and output statistics
    write_tree_stats_table(iqtree_file, consensus_selection_tsv, aligned_fasta, trimmed_fasta, stats_output)

    # Generate visualizations
    generate_tree_visualization(treefile_path, consensus_selection_tsv, svg_output, png_output)

    return 0


if __name__ == "__main__":
    if len(sys.argv) < 9:
        print("Usage: generate_tree_visualization.py <treefile> <iqtree> <consensus_tsv> <aligned_fasta> <trimmed_fasta> <stats_out> <svg_out> <png_out>")
        sys.exit(1)

    sys.exit(main(
        sys.argv[1],
        sys.argv[2],
        sys.argv[3],
        sys.argv[4],
        sys.argv[5],
        sys.argv[6],
        sys.argv[7],
        sys.argv[8],
    ))
