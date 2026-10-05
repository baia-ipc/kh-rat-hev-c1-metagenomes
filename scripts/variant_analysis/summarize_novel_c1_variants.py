#!/usr/bin/env python3
"""
Summarize novel-to-C1-references substitutions as compact, readable labels.

Method:
- takes the sample-vs-C1-reference comparison table and keeps only rows with
  seen_in_c1_references == 0 (not found in any of the 36 C1 reference genomes)
- collapses each into a short label (matching HPV's summary-table convention:
  ref+pos+alt(amino-acid change), or ref+pos+alt(syn) for synonymous changes)
- groups labels by sample x ORF into one row per group, so a reviewer can
  scan each sample's genuinely novel substitutions at a glance instead of
  reading through the full per-substitution comparison table

Usage:
    summarize_novel_c1_variants.py [options] --comparison-tsv PATH --output-tsv PATH

Options:
    --comparison-tsv PATH   sample_vs_c1_reference_comparison.tsv (from
                            compare_orf_variants_to_c1_references.py).
    --output-tsv PATH       Write the per-sample x per-ORF novel-variant
                            summary here (required).
    -v --verbose            Enable verbose logging.
    -q --quiet              Suppress log output.
    -V --version             Show the script version and exit.
    -h --help               Show this help message and exit.
"""

from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"

OUTPUT_COLS = ["run", "sample", "gene", "n_unshared", "unshared_variants"]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_label(row: dict[str, str]) -> str:
    # e.g. "C1012T(L334L)" for a missense/synonymous change, "C1012T" if the
    # amino-acid change field is empty or unparseable (e.g. a @-backreference
    # row, which carries no amino_acid_change of its own).
    ref, pos, alt = row["ref"], row["pos"], row["alt"]
    dna = f"{ref}{pos}{alt}"
    aa_change = row.get("amino_acid_change", "")
    consequence = row.get("Consequence", "")
    if consequence == "ambiguous":
        # The base change is real, but another base in the codon is an IUPAC
        # ambiguity code, so its effect on the amino acid is uncertain.
        return f"{dna}(ambiguous)"
    match = re.match(r"^(\d+)([A-Za-z*])>(\d+)?([A-Za-z*])$", aa_change)
    if match:
        aa_pos, aa_ref, _, aa_alt = match.groups()
        suffix = "syn" if aa_ref == aa_alt else f"{aa_ref}{aa_pos}{aa_alt}"
        return f"{dna}({suffix})"
    if consequence and not consequence.startswith("@"):
        return f"{dna}({consequence})"
    return dna


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    rows = read_tsv(Path(args["--comparison-tsv"]))
    novel_rows = [r for r in rows if r.get("seen_in_c1_references") == "0"]

    grouped: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    for row in novel_rows:
        key = (row["run"], row["sample"], row["gene"])
        grouped[key].append(build_label(row))

    output_path = Path(args["--output-tsv"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(OUTPUT_COLS) + "\n")
        for key in sorted(grouped):
            run, sample, gene = key
            labels = grouped[key]
            out.write("\t".join([run, sample, gene, str(len(labels)), ", ".join(labels)]) + "\n")

    logger.info(f"Wrote {len(grouped)} sample x ORF novel-variant summary rows -> {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
