#!/usr/bin/env python3
"""
Parse a tblastn tabular hit table into a per-feature presence summary.

The tblastn run is expected to use `-outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"`.
Each query is a reference protein; each subject is a consensus contig.

Usage:
    parse_tblastn_hits.py [options]

Options:
    --sample LABEL              Sample identifier (required).
    --assembler LABEL           Assembler label (required).
    --hits PATH                 Path to tblastn output (required).
    --reference-features PATH   Reference features TSV (required).
    --summary-tsv PATH          Output TSV path (required).
    --full-subject-cov FLOAT    Subject coverage at/above which to call `full` [default: 0.80].
    --full-identity FLOAT       Identity at/above which to call `full` [default: 0.70].
    --partial-subject-cov FLOAT Subject coverage at/above which to call `partial` [default: 0.30].
    --partial-identity FLOAT    Identity at/above which to call `partial` [default: 0.50].
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"

BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
]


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


def parse_blast(path: pathlib.Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    if not path.exists() or path.stat().st_size == 0:
        return rows
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < len(BLAST_COLUMNS):
                fields += [""] * (len(BLAST_COLUMNS) - len(fields))
            row = dict(zip(BLAST_COLUMNS, fields))
            rows.append(row)
    return rows


def query_token(query: str) -> str:
    return query.strip().split()[0] if query else query


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted((min(a, b), max(a, b)) for a, b in intervals)
    merged = [intervals[0]]
    for start, end in intervals[1:]:
        prev_start, prev_end = merged[-1]
        if start <= prev_end:
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return merged


def coverage_fraction(intervals: list[tuple[int, int]], total_length: int) -> float:
    if total_length <= 0:
        return 0.0
    merged = merge_intervals(intervals)
    covered = sum(end - start + 1 for start, end in merged)
    return min(1.0, covered / float(total_length))


def read_reference_genes(path: pathlib.Path) -> list[str]:
    genes: list[str] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            gene = (row.get("gene_name") or "").strip()
            if gene:
                genes.append(gene)
    return genes


def classify(
    subject_cov: float,
    identity: float,
    full_subject_cov: float,
    full_identity: float,
    partial_subject_cov: float,
    partial_identity: float,
) -> str:
    if subject_cov >= full_subject_cov and identity >= full_identity:
        return "full"
    if subject_cov >= partial_subject_cov and identity >= partial_identity:
        return "partial"
    return "absent"


def parse_tblastn(
    sample: str,
    assembler: str,
    hits_path: str,
    reference_features: str,
    summary_tsv: str,
    full_subject_cov: float,
    full_identity: float,
    partial_subject_cov: float,
    partial_identity: float,
) -> int:
    hits = parse_blast(pathlib.Path(hits_path))
    by_gene: dict[str, list[dict[str, str]]] = {}
    for row in hits:
        gene = query_token(row["qseqid"])
        if not gene:
            continue
        by_gene.setdefault(gene, []).append(row)

    reference_genes = read_reference_genes(pathlib.Path(reference_features))
    if not reference_genes:
        raise SystemExit(
            f"Reference features TSV `{reference_features}` has no `gene_name` rows."
        )

    sample_label = f"{sample}.{assembler}"
    header = [
        "Sample",
        "Assembler",
        "gene_name",
        "status",
        "best_contig",
        "best_pct_identity",
        "best_e_value",
        "subject_cov_fraction",
        "subject_length",
        "consensus_start",
        "consensus_end",
        "consensus_span_nt",
        "n_hsps",
    ]
    rows: list[list[str]] = []
    for gene in reference_genes:
        gene_hits = by_gene.get(gene, [])
        if not gene_hits:
            rows.append(
                [
                    sample_label,
                    assembler,
                    gene,
                    "absent",
                    "",
                    "",
                    "",
                    "0.0",
                    "0",
                    "",
                    "",
                    "0",
                    "0",
                ]
            )
            continue

        try:
            subject_length = int(gene_hits[0].get("qlen") or 0)
        except ValueError:
            subject_length = 0

        intervals: list[tuple[int, int]] = []
        consensus_intervals: list[tuple[int, int]] = []
        best_pident = -1.0
        best_e = float("inf")
        best_contig = ""
        for hsp in gene_hits:
            try:
                qstart = int(hsp["qstart"])
                qend = int(hsp["qend"])
                sstart = int(hsp["sstart"])
                send = int(hsp["send"])
                pident = float(hsp["pident"])
                e_value = float(hsp["evalue"]) if hsp["evalue"] not in ("", "0") else 0.0
            except ValueError:
                continue
            intervals.append((qstart, qend))
            consensus_intervals.append((min(sstart, send), max(sstart, send)))
            if pident > best_pident or (pident == best_pident and e_value < best_e):
                best_pident = pident
                best_e = e_value
                best_contig = hsp.get("sseqid", "")

        # Restrict consensus-span calculation to HSPs that land on the best contig so the
        # extent stays meaningful even when paralogous hits land elsewhere.
        same_contig_consensus = [
            (min(int(h["sstart"]), int(h["send"])), max(int(h["sstart"]), int(h["send"])))
            for h in gene_hits
            if h.get("sseqid") == best_contig
        ]
        if same_contig_consensus:
            merged_consensus = merge_intervals(same_contig_consensus)
            consensus_start = min(start for start, _ in merged_consensus)
            consensus_end = max(end for _, end in merged_consensus)
            consensus_span = consensus_end - consensus_start + 1
        else:
            consensus_start = 0
            consensus_end = 0
            consensus_span = 0

        subject_cov_fraction = coverage_fraction(intervals, subject_length)
        identity_fraction = best_pident / 100.0 if best_pident > 0 else 0.0
        status = classify(
            subject_cov_fraction,
            identity_fraction,
            full_subject_cov,
            full_identity,
            partial_subject_cov,
            partial_identity,
        )
        rows.append(
            [
                sample_label,
                assembler,
                gene,
                status,
                best_contig,
                f"{best_pident:.2f}" if best_pident >= 0 else "",
                f"{best_e:.1e}" if best_e != float("inf") else "",
                f"{subject_cov_fraction:.3f}",
                str(subject_length),
                str(consensus_start) if consensus_start else "",
                str(consensus_end) if consensus_end else "",
                str(consensus_span),
                str(len(gene_hits)),
            ]
        )

    with pathlib.Path(summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
    logger.info("Wrote tBLASTn presence summary with {} row(s).", len(rows))
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    set_logger(bool(arguments["--verbose"]), bool(arguments["--quiet"]))
    sys.exit(
        parse_tblastn(
            sample=require_option(arguments["--sample"], "--sample"),
            assembler=require_option(arguments["--assembler"], "--assembler"),
            hits_path=require_option(arguments["--hits"], "--hits"),
            reference_features=require_option(
                arguments["--reference-features"], "--reference-features"
            ),
            summary_tsv=require_option(arguments["--summary-tsv"], "--summary-tsv"),
            full_subject_cov=float(arguments["--full-subject-cov"] or 0.80),
            full_identity=float(arguments["--full-identity"] or 0.70),
            partial_subject_cov=float(arguments["--partial-subject-cov"] or 0.30),
            partial_identity=float(arguments["--partial-identity"] or 0.50),
        )
    )
