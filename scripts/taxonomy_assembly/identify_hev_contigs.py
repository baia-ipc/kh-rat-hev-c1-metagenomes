#!/usr/bin/env python3
"""
Summarize BLAST hits and identify HEV-supported contigs.

Usage:
    identify_hev_contigs.py [options] <sample_id> <assembler> <blast_tsv>
        <min_hit_length> <min_identity>

Arguments:
    <sample_id>        Sample identifier.
    <assembler>        Assembler name.
    <blast_tsv>        BLAST tabular output.
    <min_hit_length>   Minimum alignment length to keep a HEV hit.
    <min_identity>     Minimum percent identity to keep a HEV hit.

Options:
    --ambiguity-bitscore-fraction FLOAT  Fraction of the best bitscore above
                                         which an alternative reference makes
                                         a contig draft-ambiguous [default: 0.95].
    -j --summary-json PATH               Write the summary JSON to PATH.
    -t --summary-tsv PATH                Write the summary TSV to PATH.
    -o --output-tsv PATH                 Write the per-contig hit table to PATH.
    -v --verbose                         Enable verbose logging.
    -q --quiet                           Suppress log output.
    -V --version                         Show the script version and exit.
    -h --help                            Show this help message and exit.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
from collections import defaultdict

from docopt import docopt
from loguru import logger


VERSION = "0.2.0"
BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qlen",
    "slen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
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
    if value:
        return value
    raise SystemExit(f"Missing required option `{option_name}`.")


def read_hits(path: pathlib.Path) -> list[dict[str, object]]:
    hits: list[dict[str, object]] = []
    if not path.exists() or path.stat().st_size == 0:
        return hits
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) != len(BLAST_COLUMNS):
                continue
            hit: dict[str, object] = dict(zip(BLAST_COLUMNS, row))
            for key in [
                "pident",
                "length",
                "qlen",
                "slen",
                "qstart",
                "qend",
                "sstart",
                "send",
                "bitscore",
            ]:
                hit[key] = (
                    float(hit[key]) if key in {"pident", "bitscore"} else int(hit[key])
                )
            hits.append(hit)
    return hits


def unique_span(hits: list[dict[str, object]]) -> int:
    intervals: list[tuple[int, int]] = []
    for hit in hits:
        start = min(int(hit["sstart"]), int(hit["send"]))
        end = max(int(hit["sstart"]), int(hit["send"]))
        intervals.append((start, end))
    if not intervals:
        return 0
    intervals.sort()
    merged: list[list[int]] = [[intervals[0][0], intervals[0][1]]]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return sum(end - start + 1 for start, end in merged)


def is_qualifying_hit(
    hit: dict[str, object],
    min_hit_length: int,
    min_identity: float,
) -> bool:
    return (
        int(hit["length"]) >= min_hit_length
        and float(hit["pident"]) >= min_identity
    )


def hit_sort_key(hit: dict[str, object]) -> tuple[float, int, float]:
    return (
        float(hit["bitscore"]),
        int(hit["length"]),
        float(hit["pident"]),
    )


def orientation(hit: dict[str, object]) -> str:
    return "reverse" if int(hit["sstart"]) > int(hit["send"]) else "forward"


def reference_ambiguity_ratio(
    best_hit: dict[str, object],
    qualifying_hits: list[dict[str, object]],
) -> float:
    best_bitscore = float(best_hit["bitscore"])
    if best_bitscore <= 0:
        return 0.0
    competing_scores = [
        float(hit["bitscore"])
        for hit in qualifying_hits
        if str(hit["sseqid"]) != str(best_hit["sseqid"])
    ]
    if not competing_scores:
        return 0.0
    return max(competing_scores) / best_bitscore


def summarize_references(
    qualifying_hits: list[dict[str, object]],
) -> tuple[str, dict[str, float]]:
    by_reference: dict[str, float] = defaultdict(float)
    for hit in qualifying_hits:
        by_reference[str(hit["sseqid"])] = max(
            by_reference[str(hit["sseqid"])],
            float(hit["bitscore"]),
        )
    summary = ",".join(
        f"{reference}:{score:.2f}"
        for reference, score in sorted(
            by_reference.items(),
            key=lambda item: (-item[1], item[0]),
        )
    )
    return summary, dict(by_reference)


def identify_hev_contigs(
    sample_id: str,
    assembler: str,
    blast_tsv: str,
    min_hit_length: int,
    min_identity: float,
    ambiguity_bitscore_fraction: float,
    summary_json: str,
    summary_tsv: str,
    output_tsv: str,
) -> int:
    hits = read_hits(pathlib.Path(blast_tsv))
    by_contig: dict[str, list[dict[str, object]]] = defaultdict(list)
    for hit in hits:
        by_contig[str(hit["qseqid"])].append(hit)

    supported_hits: list[dict[str, object]] = []
    draft_eligible_hits: list[dict[str, object]] = []
    rows: list[list[object]] = []
    best_reference = ""
    best_bitscore = 0.0

    for contig_id, contig_hits in sorted(by_contig.items()):
        qualifying_hits = [
            hit
            for hit in contig_hits
            if is_qualifying_hit(hit, min_hit_length, min_identity)
        ]
        if qualifying_hits:
            best_hit = max(qualifying_hits, key=hit_sort_key)
            best_reference = (
                str(best_hit["sseqid"])
                if float(best_hit["bitscore"]) > best_bitscore
                else best_reference
            )
            best_bitscore = max(best_bitscore, float(best_hit["bitscore"]))
        else:
            best_hit = max(contig_hits, key=hit_sort_key)

        ambiguity_ratio = reference_ambiguity_ratio(best_hit, qualifying_hits)
        draft_eligible = bool(qualifying_hits) and ambiguity_ratio < ambiguity_bitscore_fraction
        qualifying_reference_summary, reference_scores = summarize_references(
            qualifying_hits
        )
        if qualifying_hits:
            supported_hits.append(best_hit)
        if draft_eligible:
            draft_eligible_hits.append(best_hit)

        rows.append(
            [
                sample_id,
                assembler,
                contig_id,
                best_hit["sseqid"],
                f"{float(best_hit['pident']):.2f}",
                int(best_hit["length"]),
                int(best_hit["qlen"]),
                int(best_hit["slen"]),
                min(int(best_hit["qstart"]), int(best_hit["qend"])),
                max(int(best_hit["qstart"]), int(best_hit["qend"])),
                min(int(best_hit["sstart"]), int(best_hit["send"])),
                max(int(best_hit["sstart"]), int(best_hit["send"])),
                orientation(best_hit),
                f"{float(best_hit['bitscore']):.2f}",
                f"{ambiguity_ratio:.4f}",
                qualifying_reference_summary,
                "yes" if draft_eligible else "no",
                "yes" if qualifying_hits else "no",
            ]
        )

    if draft_eligible_hits:
        best_reference = max(
            draft_eligible_hits,
            key=lambda hit: hit_sort_key(hit),
        )["sseqid"]
        best_bitscore = max(float(hit["bitscore"]) for hit in draft_eligible_hits)

    summary_status = "ok" if draft_eligible_hits else "no_hev_contig"
    if supported_hits and not draft_eligible_hits:
        summary_status = "ambiguous_hev_contigs"

    summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "contigs_with_hits": len(rows),
        "hev_contig_count": len(supported_hits),
        "draft_eligible_contig_count": len(draft_eligible_hits),
        "discarded_ambiguous_contig_count": max(
            len(supported_hits) - len(draft_eligible_hits), 0
        ),
        "best_reference": best_reference,
        "best_reference_length_bp": max(
            (
                int(hit["slen"])
                for hit in draft_eligible_hits
                if str(hit["sseqid"]) == best_reference
            ),
            default=0,
        ),
        "strongest_bitscore": round(best_bitscore, 2),
        "hev_span_bp": unique_span(supported_hits),
        "draft_eligible_hev_span_bp": unique_span(draft_eligible_hits),
        "status": summary_status,
    }

    with pathlib.Path(output_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Contig",
                "Best reference",
                "Best identity (%)",
                "Best hit length",
                "Contig length",
                "Reference length",
                "Query start",
                "Query end",
                "Subject start",
                "Subject end",
                "Orientation",
                "Best bitscore",
                "Reference ambiguity ratio",
                "Qualifying references",
                "Draft eligible",
                "HEV supported",
            ]
        )
        writer.writerows(rows)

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
                "Contigs with hits",
                "HEV contigs",
                "Draft-eligible contigs",
                "Discarded ambiguous contigs",
                "Best reference",
                "Best reference length bp",
                "Strongest bitscore",
                "HEV span bp",
                "Draft-eligible HEV span bp",
                "Status",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                len(rows),
                len(supported_hits),
                len(draft_eligible_hits),
                summary["discarded_ambiguous_contig_count"],
                best_reference,
                summary["best_reference_length_bp"],
                f"{best_bitscore:.2f}",
                summary["hev_span_bp"],
                summary["draft_eligible_hev_span_bp"],
                summary_status,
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
    blast_tsv = str(arguments["<blast_tsv>"])
    min_hit_length = int(arguments["<min_hit_length>"])
    min_identity = float(arguments["<min_identity>"])
    ambiguity_bitscore_fraction = float(arguments["--ambiguity-bitscore-fraction"])
    summary_json = require_option(arguments["--summary-json"], "--summary-json")
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")
    output_tsv = require_option(arguments["--output-tsv"], "--output-tsv")

    sys.exit(
        identify_hev_contigs(
            sample_id=sample_id,
            assembler=assembler,
            blast_tsv=blast_tsv,
            min_hit_length=min_hit_length,
            min_identity=min_identity,
            ambiguity_bitscore_fraction=ambiguity_bitscore_fraction,
            summary_json=summary_json,
            summary_tsv=summary_tsv,
            output_tsv=output_tsv,
        )
    )
