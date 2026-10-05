#!/usr/bin/env python3
"""
Summarize sample-vs-C1-reference comparison counts per sample x ORF.

Method:
- groups the comparison table (one row per changed base) by
  (run, sample, gene) and counts how many are shared with at least one C1
  reference genome vs. novel (seen_in_c1_references == 0), alongside the
  total, n_nucleotide_substitutions (same count and name as in
  orf_variants_summary.tsv)

Usage:
    summarize_c1_comparison_counts.py [options] --comparison-tsv PATH --output-tsv PATH

Options:
    --comparison-tsv PATH   sample_vs_c1_reference_comparison.tsv (from
                            compare_orf_variants_to_c1_references.py).
    --output-tsv PATH       Write the per-sample x per-ORF count summary here
                            (required).
    -v --verbose            Enable verbose logging.
    -q --quiet              Suppress log output.
    -V --version            Show the script version and exit.
    -h --help               Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"

OUTPUT_COLS = [
    "run", "sample", "gene",
    "n_nucleotide_substitutions", "shared_with_c1_references", "novel_vs_c1",
]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    rows = read_tsv(Path(args["--comparison-tsv"]))

    counts: dict[tuple[str, str, str], dict[str, int]] = defaultdict(
        lambda: {"total": 0, "shared": 0, "novel": 0}
    )
    for row in rows:
        key = (row["run"], row["sample"], row["gene"])
        counts[key]["total"] += 1
        if row.get("seen_in_c1_references") == "0":
            counts[key]["novel"] += 1
        else:
            counts[key]["shared"] += 1

    output_path = Path(args["--output-tsv"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(OUTPUT_COLS) + "\n")
        for key in sorted(counts):
            run, sample, gene = key
            c = counts[key]
            out.write("\t".join([
                run, sample, gene, str(c["total"]), str(c["shared"]), str(c["novel"]),
            ]) + "\n")

    logger.info(f"Wrote {len(counts)} sample x ORF comparison-count rows -> {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
