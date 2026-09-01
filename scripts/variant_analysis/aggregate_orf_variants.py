#!/usr/bin/env python3
"""
Concatenate per-sample ORF variant/indel TSVs (from call_orf_variants.py) into
one combined table.

All input files share the same column header (either the variant table's
columns or the indel table's columns); rows are appended in the order the
files are given, with the header written once.

Usage:
    aggregate_orf_variants.py [options] --output-tsv PATH <sample_tsv>...

Arguments:
    <sample_tsv>...   Per-sample TSVs to concatenate (all sharing one schema).

Options:
    --output-tsv PATH   Write the combined table here (required).
    -v --verbose        Enable verbose logging.
    -q --quiet          Suppress log output.
    -V --version        Show the script version and exit.
    -h --help           Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_rows(paths: list[str]) -> tuple[list[str], list[dict[str, str]]]:
    cols: list[str] | None = None
    rows: list[dict[str, str]] = []
    for path_str in paths:
        with Path(path_str).open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if cols is None:
                cols = reader.fieldnames
            elif reader.fieldnames != cols:
                raise SystemExit(
                    f"Column mismatch: `{path_str}` has {reader.fieldnames}, "
                    f"expected {cols} (from an earlier file)."
                )
            for row in reader:
                rows.append(row)
    if cols is None:
        raise SystemExit("No input files given.")
    return cols, rows


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    cols, rows = read_rows(args["<sample_tsv>"])

    output_path = Path(args["--output-tsv"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(cols) + "\n")
        for row in rows:
            out.write("\t".join(row.get(c, "") for c in cols) + "\n")

    logger.info(f"Combined {len(args['<sample_tsv>'])} files into {len(rows)} rows -> {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
