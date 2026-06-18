#!/usr/bin/env python3
"""
Generate read-coverage plots across the HEV-C1 reference.

Input: a per-position depth TSV (samtools depth -a of reads mapped to the
    HEV-C1 reference with bwa mem), or a BAM file as a fallback.
Output: SVG plot showing coverage depth across the reference sequence.

Usage:
    python generate_reference_coverage_plots.py --depth-tsv <depth.tsv> \
        --output <output.svg> \
        [--summary-json <summary.json>] [--title <isolate>]
"""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    import pandas as pd
    import matplotlib.pyplot as plt
    import numpy as np
except ImportError as e:
    print(f"Error: Missing required packages. Install with:", file=sys.stderr)
    print("conda install pandas matplotlib numpy samtools", file=sys.stderr)
    sys.exit(1)


def generate_coverage_from_bam(bam_file: Path) -> pd.DataFrame:
    """Generate per-position depth from BAM file using samtools depth."""
    try:
        result = subprocess.run(
            ['samtools', 'depth', '-a', str(bam_file)],
            capture_output=True,
            text=True,
            check=True
        )
        # Parse samtools depth output (one row per position)
        lines = result.stdout.strip().split('\n')
        if not lines:
            raise ValueError("samtools depth returned empty output")

        # Read into DataFrame
        from io import StringIO
        df = pd.read_csv(StringIO(result.stdout), sep='\t', header=None,
                        names=['rname', 'pos', 'depth'])
        return df
    except subprocess.CalledProcessError as e:
        print(f"Error running samtools depth: {e.stderr}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error generating depth from BAM {bam_file}: {e}", file=sys.stderr)
        sys.exit(1)


def read_depth_tsv(depth_file: Path) -> pd.DataFrame:
    """Read a precomputed per-position depth TSV (samtools depth -a output)."""
    if depth_file.stat().st_size == 0:
        return pd.DataFrame(columns=['rname', 'pos', 'depth'])
    return pd.read_csv(
        depth_file, sep='\t', header=None, names=['rname', 'pos', 'depth']
    )


def read_consensus_fasta_length(fasta_file: Path) -> int:
    """Get consensus sequence length from FASTA file."""
    try:
        total_length = 0
        with open(fasta_file, 'r') as f:
            for line in f:
                if not line.startswith('>'):
                    total_length += len(line.strip())
        return total_length
    except Exception as e:
        print(f"Error reading FASTA file {fasta_file}: {e}", file=sys.stderr)
        return 0


def parse_args():
    parser = argparse.ArgumentParser(
        description='Generate coverage plot from consensus BAM and FASTA files',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    parser.add_argument(
        'bam_file',
        type=Path,
        nargs='?',
        default=None,
        help='Consensus BAM file (reads mapped to consensus sequence). '
             'Optional when --depth-tsv is given.'
    )
    parser.add_argument(
        'fasta_file',
        type=Path,
        nargs='?',
        default=None,
        help='Consensus FASTA file (unused; kept for backwards compatibility)'
    )
    parser.add_argument(
        '--depth-tsv',
        type=Path,
        default=None,
        help='Precomputed per-position depth TSV (samtools depth -a output: '
             'rname, pos, depth). When given, the BAM is not read.'
    )
    parser.add_argument(
        '--output',
        type=Path,
        required=True,
        help='Output SVG file path'
    )
    parser.add_argument(
        '--summary-json',
        type=Path,
        help='Optional path for coverage summary JSON file'
    )
    parser.add_argument(
        '--min-coverage',
        type=int,
        default=0,
        help='Minimum coverage threshold for reference line (default: 0, no line)'
    )
    parser.add_argument(
        '--title',
        type=str,
        default=None,
        help='Label to use in the plot title (defaults to the BAM reference name)'
    )
    return parser.parse_args()


def generate_plot(
    df: pd.DataFrame,
    output_file: Path,
    min_coverage: int = 0,
    title: str = None
) -> dict:
    """
    Generate SVG coverage plot from depth dataframe.

    Args:
        df: DataFrame from samtools depth output
        output_file: Path to save SVG
        min_coverage: Optional minimum coverage threshold to display
        title: Optional label for the plot title (defaults to the BAM
            reference name)

    Returns:
        dict with plot status and statistics
    """
    if df.empty:
        print("Warning: Empty depth file", file=sys.stderr)
        return {
            "status": "empty",
            "reason": "no coverage data"
        }

    # Get reference info from first row
    try:
        ref_name = df.iloc[0]['rname']
        end_pos = len(df)  # Total number of positions
    except (KeyError, IndexError) as e:
        print(f"Error: Missing expected columns in depth file: {e}", file=sys.stderr)
        return {
            "status": "error",
            "reason": f"invalid depth format: {str(e)}"
        }

    # Extract position and depth data
    try:
        positions = df['pos'].values
        depths = df['depth'].values
    except KeyError as e:
        print(f"Error: Expected columns not found: {e}", file=sys.stderr)
        return {
            "status": "error",
            "reason": f"missing column: {str(e)}"
        }

    # Calculate statistics
    valid_depths = depths[depths > 0]
    mean_depth = float(np.mean(valid_depths)) if len(valid_depths) > 0 else 0.0
    max_depth = float(np.max(depths)) if len(depths) > 0 else 0.0
    covered_bases = int(np.sum(depths > 0))
    total_bases = len(depths)
    coverage_pct = (covered_bases / total_bases * 100) if total_bases > 0 else 0.0

    # Create figure
    fig, ax = plt.subplots(figsize=(14, 6), dpi=100)
    fig.subplots_adjust(top=0.86, left=0.09, right=0.97, bottom=0.12)

    # Plot coverage as filled area chart
    ax.fill_between(positions, depths, alpha=0.6, color='steelblue', label='Coverage depth')
    ax.plot(positions, depths, color='darkblue', linewidth=0.8, alpha=0.7)

    # Add minimum coverage threshold line if specified
    if min_coverage > 0:
        ax.axhline(
            y=min_coverage,
            color='red',
            linestyle='--',
            linewidth=1.5,
            label=f'Min depth threshold ({min_coverage}x)',
            alpha=0.7
        )

    # Formatting
    ax.set_xlabel('Reference Position (bp)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Coverage Depth (reads)', fontsize=12, fontweight='bold')
    title_label = title if title else ref_name
    ax.set_title(
        f'Coverage Profile: {title_label}\n({int(end_pos):,} bp)',
        fontsize=14,
        fontweight='bold',
        pad=10
    )
    ax.grid(True, alpha=0.3, linestyle=':')
    ax.legend(loc='upper right', fontsize=10)

    # Format axes with thousand separators
    ax.ticklabel_format(style='plain', axis='x')
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{int(x):,}'))

    # Save as SVG
    try:
        fig.savefig(output_file, format='svg', dpi=100)
        plt.close(fig)
        print(f"Coverage plot saved to: {output_file}")
    except Exception as e:
        print(f"Error saving plot to {output_file}: {e}", file=sys.stderr)
        plt.close(fig)
        return {
            "status": "error",
            "reason": f"failed to save SVG: {str(e)}"
        }

    return {
        "status": "ok",
        "reference": str(ref_name),
        "reference_length": int(total_bases),
        "mean_depth": round(mean_depth, 2),
        "max_depth": round(max_depth, 2),
        "coverage_pct": round(coverage_pct, 2),
        "covered_bases": int(covered_bases),
        "total_bases": int(total_bases),
        "output_file": str(output_file.absolute())
    }


def main():
    args = parse_args()

    # Obtain per-position depth either from a precomputed TSV or from a BAM.
    if args.depth_tsv is not None:
        if not args.depth_tsv.exists():
            print(f"Error: depth TSV not found: {args.depth_tsv}", file=sys.stderr)
            sys.exit(1)
        print(f"Reading coverage from depth TSV: {args.depth_tsv}")
        df = read_depth_tsv(args.depth_tsv)
        print(f"Read {len(df)} coverage rows from depth TSV")
    else:
        if args.bam_file is None:
            print("Error: provide either a BAM file or --depth-tsv.", file=sys.stderr)
            sys.exit(1)
        if not args.bam_file.exists():
            print(f"Error: BAM file not found: {args.bam_file}", file=sys.stderr)
            sys.exit(1)
        print(f"Generating coverage from BAM: {args.bam_file}")
        df = generate_coverage_from_bam(args.bam_file)
        print(f"Generated {len(df)} coverage rows from BAM")

    # Generate plot
    print(f"Generating coverage plot: {args.output}")
    summary = generate_plot(df, args.output, min_coverage=args.min_coverage, title=args.title)

    # Write summary JSON if requested
    if args.summary_json:
        try:
            args.summary_json.parent.mkdir(parents=True, exist_ok=True)
            with open(args.summary_json, 'w') as f:
                json.dump(summary, f, indent=2)
            print(f"Coverage summary saved to: {args.summary_json}")
        except Exception as e:
            print(f"Warning: Could not write summary JSON: {e}", file=sys.stderr)

    # Exit with error if plot generation failed
    if summary["status"] != "ok":
        print(f"Error: Plot generation failed: {summary.get('reason', 'unknown')}", file=sys.stderr)
        sys.exit(1)

    print(f"✓ Successfully generated coverage plot for {summary['reference']}")


if __name__ == '__main__':
    main()
