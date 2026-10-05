#!/usr/bin/env python3
"""
Compare sample ORF substitutions against known HEV-C1 reference diversity.

Method:
- builds a lookup, once, from the C1 reference-panel substitution table:
  (gene, pos, ref, alt) -> set of reference accessions carrying that exact
  nucleotide change (same key shape HPV's compare_lineage_snps.py uses)
- for each sample substitution, looks up that same key and reports how many
  (and which) C1 reference genomes already carry it, so a substitution can be
  told apart as "already seen in known C1 diversity" vs "novel to this sample"

Usage:
    compare_orf_variants_to_c1_references.py [options] --sample-variants PATH --reference-variants PATH --output-tsv PATH

Options:
    --sample-variants PATH      Combined sample ORF substitution table
                                (orf_variants.tsv from aggregate_orf_variants.py).
    --reference-variants PATH   Combined C1 reference-panel substitution table
                                (same schema, one row per reference genome).
    --output-tsv PATH           Write the comparison table here (required).
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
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
    "run", "sample", "gene", "chrom", "pos", "ref", "alt", "Consequence",
    "amino_acid_change", "dna_change",
    "seen_in_c1_references", "matching_c1_references",
]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def is_concrete_base(alt: str) -> bool:
    # An IUPAC ambiguity code (e.g. Y = C or T) is not a known allele, so it
    # can be neither "shared with" nor "novel vs" the C1 references.
    return alt in {"A", "C", "G", "T"}


def build_reference_index(rows: list[dict[str, str]]) -> dict[tuple[str, str, str, str], set[str]]:
    # Key is the exact nucleotide substitution identity, independent of
    # codon-grouping (@-backreference rows are included: they still describe
    # a real base change at a real position, just one that's part of a
    # multi-base codon event).
    index: dict[tuple[str, str, str, str], set[str]] = defaultdict(set)
    for row in rows:
        if not is_concrete_base(row["alt"]):
            continue
        key = (row["gene"], row["pos"], row["ref"], row["alt"])
        index[key].add(row["sample"])
    return index


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    sample_rows = read_tsv(Path(args["--sample-variants"]))
    reference_rows = read_tsv(Path(args["--reference-variants"]))
    reference_index = build_reference_index(reference_rows)

    output_path = Path(args["--output-tsv"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(OUTPUT_COLS) + "\n")
        for row in sample_rows:
            if not is_concrete_base(row["alt"]):
                continue
            key = (row["gene"], row["pos"], row["ref"], row["alt"])
            matches = sorted(reference_index.get(key, set()))
            out.write("\t".join([
                row["run"], row["sample"], row["gene"], row["chrom"],
                row["pos"], row["ref"], row["alt"], row["Consequence"],
                row["amino_acid_change"], row["dna_change"],
                str(len(matches)), ",".join(matches),
            ]) + "\n")

    logger.info(f"Compared {len(sample_rows)} sample substitutions against "
                f"{len(reference_index)} distinct C1-reference substitution keys "
                f"-> {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
