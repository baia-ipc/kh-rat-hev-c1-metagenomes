#!/usr/bin/env python3
"""
Summarize one assembly FASTA into machine-readable metrics.

Usage:
    summarize_assembly_fasta.py [options] <sample_id> <assembler>
        <assembly_fasta> <published_relative_path>

Arguments:
    <sample_id>               Sample identifier.
    <assembler>               Assembler name.
    <assembly_fasta>          Assembly FASTA file to summarize.
    <published_relative_path> Run-relative path of the published FASTA.

Options:
    -j --summary-json PATH  Write the summary JSON to PATH.
    -t --summary-tsv PATH   Write the summary TSV to PATH.
    -v --verbose            Enable verbose logging.
    -q --quiet              Suppress log output.
    -V --version            Show the script version and exit.
    -h --help               Show this help message and exit.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
from typing import Iterator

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


def fasta_lengths(path: pathlib.Path) -> list[int]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    lengths: list[int] = []
    current = 0
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if current:
                    lengths.append(current)
                current = 0
                continue
            current += len(line.strip())
        if current:
            lengths.append(current)
    return lengths


def n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    ordered = sorted(lengths, reverse=True)
    half = sum(ordered) / 2.0
    running = 0
    for length in ordered:
        running += length
        if running >= half:
            return length
    return 0


def summarize_assembly_fasta(
    sample_id: str,
    assembler: str,
    assembly_fasta: str,
    published_relative_path: str,
    summary_json: str,
    summary_tsv: str,
) -> int:
    assembly_path = pathlib.Path(assembly_fasta)
    lengths = fasta_lengths(assembly_path)
    total_bp = sum(lengths)
    summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "contig_count": len(lengths),
        "total_bp": total_bp,
        "longest_contig_bp": max(lengths) if lengths else 0,
        "n50_bp": n50(lengths),
        "status": "ok" if lengths else "no_contigs",
        "assembly_relative_path": published_relative_path,
    }

    pathlib.Path(summary_json).write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    with pathlib.Path(summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Contigs",
                "Total bp",
                "Longest contig bp",
                "N50 bp",
                "Status",
                "Assembly FASTA",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                summary["contig_count"],
                total_bp,
                summary["longest_contig_bp"],
                summary["n50_bp"],
                summary["status"],
                published_relative_path,
            ]
        )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sample_id = str(arguments["<sample_id>"])
    assembler = str(arguments["<assembler>"])
    assembly_fasta = str(arguments["<assembly_fasta>"])
    published_relative_path = str(arguments["<published_relative_path>"])
    summary_json = require_option(arguments["--summary-json"], "--summary-json")
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")

    sys.exit(
        summarize_assembly_fasta(
            sample_id=sample_id,
            assembler=assembler,
            assembly_fasta=assembly_fasta,
            published_relative_path=published_relative_path,
            summary_json=summary_json,
            summary_tsv=summary_tsv,
        )
    )
