#!/usr/bin/env python3
"""
Summarise a Liftoff GFF + unmapped feature list into a flat per-feature TSV.

Usage:
    summarise_liftoff.py [options]

Options:
    --sample LABEL         Sample identifier (required).
    --assembler LABEL      Assembler label (required).
    --liftoff-gff PATH     Liftoff-produced GFF (required).
    --unmapped PATH        Liftoff `-u` unmapped feature list (required).
    --summary-tsv PATH     Output TSV path (required).
    --full-coverage FLOAT  Coverage at/above which a transfer is `full` [default: 0.80].
    --full-identity FLOAT  Identity at/above which a transfer is `full` [default: 0.80].
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys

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
    if value is None or value == "":
        raise SystemExit(f"Missing required option `{option_name}`.")
    return value


def parse_attrs(attr_field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for chunk in attr_field.split(";"):
        chunk = chunk.strip()
        if not chunk or "=" not in chunk:
            continue
        key, value = chunk.split("=", 1)
        attrs[key.strip()] = value.strip()
    return attrs


def as_float(value: str | None) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_liftoff_gff(gff_path: pathlib.Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    if not gff_path.exists():
        return rows
    with gff_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            if fields[2] != "gene":
                continue
            attrs = parse_attrs(fields[8])
            gene = (
                attrs.get("gene")
                or attrs.get("Name")
                or attrs.get("locus_tag")
                or attrs.get("ID")
                or ""
            )
            rows.append(
                {
                    "gene_name": gene,
                    "target_contig": fields[0],
                    "target_start": fields[3],
                    "target_end": fields[4],
                    "strand": fields[6],
                    "coverage": attrs.get("coverage", ""),
                    "sequence_identity": attrs.get("sequence_ID", ""),
                    "extra_copy_number": attrs.get("extra_copy_number", "0"),
                    "partial_mapping": attrs.get("partial_mapping", "False"),
                    "low_identity": attrs.get("low_identity", "False"),
                }
            )
    return rows


def parse_unmapped(path: pathlib.Path) -> list[str]:
    if not path.exists():
        return []
    out: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        token = raw.strip()
        if not token:
            continue
        if token.startswith("gene-"):
            token = token[len("gene-"):]
        out.append(token)
    return out


def classify(
    coverage: float | None,
    identity: float | None,
    full_cov: float,
    full_id: float,
) -> str:
    if coverage is None or identity is None:
        return "absent"
    if coverage >= full_cov and identity >= full_id:
        return "full"
    return "partial"


def summarise_liftoff(
    sample: str,
    assembler: str,
    liftoff_gff: str,
    unmapped: str,
    summary_tsv: str,
    full_coverage: float,
    full_identity: float,
) -> int:
    mapped_rows = parse_liftoff_gff(pathlib.Path(liftoff_gff))
    unmapped_genes = parse_unmapped(pathlib.Path(unmapped))

    header = [
        "Sample",
        "Assembler",
        "gene_name",
        "status",
        "target_contig",
        "target_start",
        "target_end",
        "strand",
        "coverage",
        "sequence_identity",
        "extra_copy_number",
        "partial_mapping",
        "low_identity",
    ]
    rows: list[list[str]] = []
    seen: set[str] = set()
    sample_label = f"{sample}.{assembler}"
    for row in mapped_rows:
        gene = row["gene_name"]
        if not gene:
            continue
        seen.add(gene)
        cov = as_float(row["coverage"])
        ident = as_float(row["sequence_identity"])
        status = classify(cov, ident, full_coverage, full_identity)
        rows.append(
            [
                sample_label,
                assembler,
                gene,
                status,
                row["target_contig"],
                row["target_start"],
                row["target_end"],
                row["strand"],
                row["coverage"],
                row["sequence_identity"],
                row["extra_copy_number"],
                row["partial_mapping"],
                row["low_identity"],
            ]
        )
    for gene in unmapped_genes:
        if gene in seen:
            continue
        rows.append(
            [
                sample_label,
                assembler,
                gene,
                "absent",
                "",
                "",
                "",
                "",
                "",
                "",
                "0",
                "False",
                "False",
            ]
        )

    with pathlib.Path(summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
    logger.info("Summarised {} Liftoff feature record(s).", len(rows))
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    set_logger(bool(arguments["--verbose"]), bool(arguments["--quiet"]))
    sys.exit(
        summarise_liftoff(
            sample=require_option(arguments["--sample"], "--sample"),
            assembler=require_option(arguments["--assembler"], "--assembler"),
            liftoff_gff=require_option(arguments["--liftoff-gff"], "--liftoff-gff"),
            unmapped=require_option(arguments["--unmapped"], "--unmapped"),
            summary_tsv=require_option(arguments["--summary-tsv"], "--summary-tsv"),
            full_coverage=float(arguments["--full-coverage"] or 0.80),
            full_identity=float(arguments["--full-identity"] or 0.80),
        )
    )
