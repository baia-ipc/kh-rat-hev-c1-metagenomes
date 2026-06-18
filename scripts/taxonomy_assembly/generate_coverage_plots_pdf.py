#!/usr/bin/env python3
"""
Combine per-isolate coverage plots into a single A4 PDF.

Input: one or more `<isolate>=<path>` entries. Each path is a BAM file by
default, or a precomputed per-position depth TSV (samtools depth -a output)
when --from-depth is given.
Output: a single A4 (portrait) PDF with the coverage plots scaled down and laid
out in a grid (default two columns by seven rows).

Usage:
    python generate_coverage_plots_pdf.py <isolate>=<path> [<isolate>=<path> ...] \
        --output <coverage_plots.pdf> [--from-depth] [--columns 2] [--rows 7]
"""

import argparse
import subprocess
import sys
from io import StringIO
from pathlib import Path

try:
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
except ImportError:
    print("Error: Missing required packages. Install with:", file=sys.stderr)
    print("conda install pandas matplotlib numpy samtools", file=sys.stderr)
    sys.exit(1)

# A4 portrait dimensions in inches.
A4_WIDTH_IN = 8.27
A4_HEIGHT_IN = 11.69


def parse_entry(entry: str):
    if "=" not in entry:
        raise argparse.ArgumentTypeError(
            f"Entry `{entry}` must be in `<isolate>=<bam>` form."
        )
    name, bam = entry.split("=", 1)
    name = name.strip()
    bam_path = Path(bam.strip())
    if not name:
        raise argparse.ArgumentTypeError(f"Entry `{entry}` has an empty isolate name.")
    return name, bam_path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Combine coverage plots into a single A4 PDF",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "entries",
        nargs="+",
        type=parse_entry,
        help="One or more `<isolate>=<bam>` entries",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output PDF file path",
    )
    parser.add_argument(
        "--from-depth",
        action="store_true",
        help="Treat each entry path as a precomputed depth TSV instead of a BAM",
    )
    parser.add_argument(
        "--columns",
        type=int,
        default=2,
        help="Number of plot columns per page (default: 2)",
    )
    parser.add_argument(
        "--rows",
        type=int,
        default=7,
        help="Number of plot rows per page (default: 7)",
    )
    return parser.parse_args()


def depth_from_bam(bam_file: Path) -> pd.DataFrame:
    """Return per-position depth for a BAM file using samtools depth -a."""
    result = subprocess.run(
        ["samtools", "depth", "-a", str(bam_file)],
        capture_output=True,
        text=True,
        check=True,
    )
    if not result.stdout.strip():
        return pd.DataFrame(columns=["rname", "pos", "depth"])
    return pd.read_csv(
        StringIO(result.stdout),
        sep="\t",
        header=None,
        names=["rname", "pos", "depth"],
    )


def depth_from_tsv(depth_file: Path) -> pd.DataFrame:
    """Read a precomputed per-position depth TSV (samtools depth -a output)."""
    if depth_file.stat().st_size == 0:
        return pd.DataFrame(columns=["rname", "pos", "depth"])
    return pd.read_csv(
        depth_file, sep="\t", header=None, names=["rname", "pos", "depth"]
    )


def draw_panel(ax, name: str, df: pd.DataFrame) -> None:
    """Render one compact coverage panel onto the given axes."""
    if df.empty:
        ax.text(0.5, 0.5, "no coverage", ha="center", va="center", fontsize=8)
        ax.set_title(name, fontsize=9, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
        return

    positions = df["pos"].values
    depths = df["depth"].values

    ax.fill_between(positions, depths, alpha=0.6, color="steelblue")
    ax.plot(positions, depths, color="darkblue", linewidth=0.4, alpha=0.7)
    ax.set_title(name, fontsize=9, fontweight="bold", pad=3)
    ax.tick_params(axis="both", labelsize=6)
    ax.grid(True, alpha=0.3, linestyle=":")
    ax.margins(x=0)


def main():
    args = parse_args()

    per_page = args.columns * args.rows
    if per_page <= 0:
        print("Error: columns and rows must be positive integers.", file=sys.stderr)
        sys.exit(1)

    panels = []
    for name, input_path in args.entries:
        if not input_path.exists():
            print(f"Error: input file not found: {input_path}", file=sys.stderr)
            sys.exit(1)
        print(f"Reading depth for {name} from {input_path}")
        if args.from_depth:
            panels.append((name, depth_from_tsv(input_path)))
        else:
            panels.append((name, depth_from_bam(input_path)))

    panels.sort(key=lambda item: item[0])

    from matplotlib.backends.backend_pdf import PdfPages

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(args.output) as pdf:
        for page_start in range(0, len(panels), per_page):
            page_panels = panels[page_start:page_start + per_page]
            fig, axes = plt.subplots(
                args.rows,
                args.columns,
                figsize=(A4_WIDTH_IN, A4_HEIGHT_IN),
            )
            axes = np.atleast_1d(axes).ravel()
            for idx, ax in enumerate(axes):
                if idx < len(page_panels):
                    name, df = page_panels[idx]
                    draw_panel(ax, name, df)
                else:
                    ax.axis("off")
            fig.supxlabel("Reference position (bp)", fontsize=9)
            fig.supylabel("Coverage depth (reads)", fontsize=9)
            fig.tight_layout(rect=(0.02, 0.02, 1, 0.98))
            pdf.savefig(fig)
            plt.close(fig)

    print(f"Coverage PDF saved to: {args.output}")


if __name__ == "__main__":
    main()
