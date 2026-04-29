#!/usr/bin/env python3
"""
Summarize contig-level taxonomy categories for one assembly FASTA.

Usage:
    summarize_contig_taxonomy.py [options] <sample_id> <assembler> <classifier>
        <classification_tsv> <db_path> <assembly_fasta>

Arguments:
    <sample_id>          Sample identifier.
    <assembler>          Assembler name.
    <classifier>         Classifier backend: `kraken2` or `centrifuge`.
    <classification_tsv> Raw contig-classification output.
    <db_path>            Classifier database path or prefix.
    <assembly_fasta>     Assembly FASTA file.

Options:
    --hev-c1-taxid TAXID   Taxonomy ID for the Hepeviridae bucket
                           [default: 3079366].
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
from dataclasses import dataclass

from docopt import docopt
from loguru import logger

from taxonomy_categories import CATEGORY_ORDER
from taxonomy_categories import classify_taxid
from taxonomy_categories import find_nodes_file
from taxonomy_categories import read_taxonomy_parents


VERSION = "0.1.0"


@dataclass
class CategoryStats:
    contig_count: int = 0
    base_count: int = 0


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


def read_fasta_lengths(path: pathlib.Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    current_name = ""
    current_length = 0
    if not path.exists() or path.stat().st_size == 0:
        return lengths
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name:
                    lengths[current_name] = current_length
                current_name = line[1:].split()[0]
                current_length = 0
                continue
            current_length += len(line)
    if current_name:
        lengths[current_name] = current_length
    return lengths


def load_kraken_assignments(classification_tsv: pathlib.Path) -> dict[str, str]:
    assignments: dict[str, str] = {}
    with classification_tsv.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            contig_id = fields[1].split()[0]
            assignments[contig_id] = fields[2].strip()
    return assignments


def load_centrifuge_assignments(classification_tsv: pathlib.Path) -> dict[str, str]:
    assignments: dict[str, tuple[int, int, str]] = {}
    with classification_tsv.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            contig_id = row.get("readID", "").split()[0]
            if not contig_id:
                continue
            taxid = str(row.get("taxID", "0")).strip()
            score = int(float(row.get("score", "0") or "0"))
            hit_length = int(float(row.get("hitLength", "0") or "0"))
            candidate = (score, hit_length, taxid)
            current = assignments.get(contig_id)
            if current is None or candidate > current:
                assignments[contig_id] = candidate
    return {
        contig_id: taxid
        for contig_id, (_score, _hit_length, taxid) in assignments.items()
    }


def load_assignments(classifier: str, classification_tsv: pathlib.Path) -> dict[str, str]:
    if classifier == "kraken2":
        return load_kraken_assignments(classification_tsv)
    if classifier == "centrifuge":
        return load_centrifuge_assignments(classification_tsv)
    raise SystemExit(f"Unsupported classifier `{classifier}`.")


def summarize_contig_taxonomy(
    sample_id: str,
    assembler: str,
    classifier: str,
    classification_tsv: str,
    db_path: str,
    assembly_fasta: str,
    hev_c1_taxid: str,
    summary_json: str,
    summary_tsv: str,
) -> int:
    lengths = read_fasta_lengths(pathlib.Path(assembly_fasta))
    assignments = load_assignments(classifier, pathlib.Path(classification_tsv))
    stats = {category: CategoryStats() for category in CATEGORY_ORDER}

    nodes_file = find_nodes_file(pathlib.Path(db_path))
    parents = read_taxonomy_parents(nodes_file) if nodes_file is not None else {}

    for contig_id, contig_length in lengths.items():
        taxid = assignments.get(contig_id, "0")
        category = classify_taxid(taxid, parents, hev_c1_taxid=hev_c1_taxid) if parents else None
        if category is None:
            continue
        stats[category].contig_count += 1
        stats[category].base_count += contig_length

    summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "classifier": classifier,
        "category_stats": {
            category: {
                "contig_count": category_stats.contig_count,
                "base_count": category_stats.base_count,
            }
            for category, category_stats in stats.items()
        },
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
                "Classifier",
                "Human contigs",
                "Human bases",
                "Bacteria contigs",
                "Bacteria bases",
                "Archaea contigs",
                "Archaea bases",
                "Hepeviridae contigs",
                "Hepeviridae bases",
                "Other viruses contigs",
                "Other viruses bases",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                classifier,
                stats["human"].contig_count,
                stats["human"].base_count,
                stats["bacteria"].contig_count,
                stats["bacteria"].base_count,
                stats["archaea"].contig_count,
                stats["archaea"].base_count,
                stats["hev_c1_family"].contig_count,
                stats["hev_c1_family"].base_count,
                stats["other_viruses"].contig_count,
                stats["other_viruses"].base_count,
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
    classifier = str(arguments["<classifier>"])
    classification_tsv = str(arguments["<classification_tsv>"])
    db_path = str(arguments["<db_path>"])
    assembly_fasta = str(arguments["<assembly_fasta>"])
    hev_c1_taxid = str(arguments["--hev-c1-taxid"])
    summary_json = require_option(arguments["--summary-json"], "--summary-json")
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")

    sys.exit(
        summarize_contig_taxonomy(
            sample_id=sample_id,
            assembler=assembler,
            classifier=classifier,
            classification_tsv=classification_tsv,
            db_path=db_path,
            assembly_fasta=assembly_fasta,
            hev_c1_taxid=hev_c1_taxid,
            summary_json=summary_json,
            summary_tsv=summary_tsv,
        )
    )
