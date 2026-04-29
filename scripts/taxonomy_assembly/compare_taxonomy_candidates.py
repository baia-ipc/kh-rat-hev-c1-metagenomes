#!/usr/bin/env python3
"""
Collect final remap summaries for all assemblers without choosing one winner.

Usage:
    compare_taxonomy_candidates.py [options] <summary_tsv>...

Arguments:
    <summary_tsv>  Per-assembler remap summary TSV files.

Options:
    -o --output-tsv PATH   Write the selected-candidate table to PATH.
    -f --status-tsv PATH   Write the final per-sample-per-assembler status table to PATH.
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys
from collections import defaultdict

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def require_option(value: str | None, option_name: str) -> str:
    if value:
        return value
    raise SystemExit(f"Missing required option `{option_name}`.")


def read_rows(paths: list[str]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path_str in paths:
        with pathlib.Path(path_str).open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                rows.append(dict(row))
    return rows


def status_rank(status: str) -> int:
    if status == "ok":
        return 0
    if status == "low_coverage_genome":
        return 1
    return 2


def sort_key(row: dict[str, str]) -> tuple[object, ...]:
    return (
        status_rank(row["Status"]),
        -float(row["Strongest bitscore"]),
        -int(row["HEV span bp"]),
        -float(row["Reference coverage breadth (%)"]),
        -float(row["Reference mean depth"]),
        0 if row["Assembler"] == "megahit" else 1,
    )


def compare_taxonomy_candidates(
    summary_tsvs: list[str],
    output_tsv: str,
    status_tsv: str,
) -> int:
    rows = read_rows(summary_tsvs)
    by_key: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        key = (row["Sample"], row["Assembler"])
        by_key[key].append(row)

    selected_rows: list[list[object]] = []
    status_rows: list[list[object]] = []
    for sample_id, assembler in sorted(by_key):
        candidates = sorted(by_key[(sample_id, assembler)], key=sort_key)
        selected = candidates[0]
        selected_rows.append(
            [
                sample_id,
                assembler,
                selected["Status"],
                selected["Selected reference"],
                selected["Selected reference length bp"],
                selected["Reference covered bp"],
                selected["Reference coverage breadth (%)"],
                selected["HEV span bp"],
                selected["Strongest bitscore"],
                selected["Reference mean depth"],
                selected["Draft remapping coverage breadth (%)"],
                selected["Draft remapping mean depth"],
                selected["Draft FASTA"],
                selected["Consensus FASTA"],
                selected["BAM"],
                selected["Depth TSV"],
                selected["Coverage TSV"],
            ]
        )
        status_rows.append(
            [
                sample_id,
                selected["Status"],
                assembler,
            ]
        )

    with pathlib.Path(output_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Selected assembler",
                "Status",
                "Selected reference",
                "Selected reference length bp",
                "Reference covered bp",
                "Reference coverage breadth (%)",
                "HEV span bp",
                "Strongest bitscore",
                "Reference mean depth",
                "Draft remapping coverage breadth (%)",
                "Draft remapping mean depth",
                "Draft FASTA",
                "Consensus FASTA",
                "BAM",
                "Depth TSV",
                "Coverage TSV",
            ]
        )
        writer.writerows(selected_rows)

    with pathlib.Path(status_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Sample", "Final status", "Assembler"])
        writer.writerows(status_rows)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    summary_tsvs = [str(path) for path in arguments["<summary_tsv>"]]
    output_tsv = require_option(arguments["--output-tsv"], "--output-tsv")
    status_tsv = require_option(arguments["--status-tsv"], "--status-tsv")

    sys.exit(
        compare_taxonomy_candidates(
            summary_tsvs=summary_tsvs,
            output_tsv=output_tsv,
            status_tsv=status_tsv,
        )
    )
