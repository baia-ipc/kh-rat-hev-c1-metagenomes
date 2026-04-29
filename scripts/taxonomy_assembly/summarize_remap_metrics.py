#!/usr/bin/env python3
"""
Summarize remap, coverage, and consensus outputs for one draft reference.

Usage:
    summarize_remap_metrics.py [options] <sample_id> <assembler>
        <draft_summary_json> <depth_tsv> <coverage_tsv> <consensus_fasta>
        <consensus_relative_path> <bam_relative_path> <depth_relative_path>
        <coverage_relative_path>

Arguments:
    <sample_id>               Sample identifier.
    <assembler>               Assembler name.
    <draft_summary_json>      Draft-reference provenance JSON.
    <depth_tsv>               samtools depth output.
    <coverage_tsv>            samtools coverage output.
    <consensus_fasta>         Consensus FASTA output.
    <consensus_relative_path> Run-relative published consensus path.
    <bam_relative_path>       Run-relative published BAM path.
    <depth_relative_path>     Run-relative published depth path.
    <coverage_relative_path>  Run-relative published coverage path.

Options:
    -j --summary-json PATH  Write the remap summary JSON to PATH.
    -t --summary-tsv PATH   Write the remap summary TSV to PATH.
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


def fasta_length(path: pathlib.Path) -> int:
    if not path.exists() or path.stat().st_size == 0:
        return 0
    total = 0
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            total += len(line.strip())
    return total


def depth_totals(path: pathlib.Path) -> tuple[int, int]:
    if not path.exists() or path.stat().st_size == 0:
        return (0, 0)
    total = 0
    positions = 0
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            total += int(fields[2])
            positions += 1
    return (total, positions)


def read_coverage_row(path: pathlib.Path) -> dict[str, str]:
    if not path.exists() or path.stat().st_size == 0:
        return {}
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        values = handle.readline().rstrip("\n").split("\t")
    if not header or not values:
        return {}
    return dict(zip(header, values))


def coverage_pct(row: dict[str, str]) -> float:
    raw = row.get("coverage")
    if raw is None:
        return 0.0
    try:
        return float(raw)
    except ValueError:
        return 0.0


def int_from_row(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw is None or raw == "":
        return 0
    try:
        return int(float(raw))
    except ValueError:
        return 0


def float_from_row(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or raw == "":
        return 0.0
    try:
        return float(raw)
    except ValueError:
        return 0.0


def infer_selected_reference_length(
    draft_summary_path: pathlib.Path,
    selected_reference: str,
) -> int:
    if not selected_reference:
        return 0
    workspace_dir: pathlib.Path | None = None
    for parent in draft_summary_path.parents:
        if parent.name == "runs":
            workspace_dir = parent.parent
            break
    if workspace_dir is None:
        return 0
    pattern = f"shared/refdata_sets/*/refdata/hev_c1_reference/{selected_reference}.fasta"
    matches = list(workspace_dir.glob(pattern))
    if not matches:
        return 0
    return fasta_length(matches[0])


def summarize_remap_metrics(
    sample_id: str,
    assembler: str,
    draft_summary_json: str,
    depth_tsv: str,
    coverage_tsv: str,
    consensus_fasta: str,
    consensus_relative_path: str,
    bam_relative_path: str,
    depth_relative_path: str,
    coverage_relative_path: str,
    summary_json: str,
    summary_tsv: str,
) -> int:
    draft_summary_path = pathlib.Path(draft_summary_json)
    draft_summary = json.loads(draft_summary_path.read_text(encoding="utf-8"))
    draft_status = str(draft_summary["status"])
    consensus_length = fasta_length(pathlib.Path(consensus_fasta))
    coverage_row = read_coverage_row(pathlib.Path(coverage_tsv))
    total_depth, draft_positions = depth_totals(pathlib.Path(depth_tsv))
    if total_depth == 0 and draft_positions == 0 and coverage_row:
        draft_positions = int_from_row(coverage_row, "endpos")
        coverage_mean_depth = float_from_row(coverage_row, "meandepth")
        total_depth = int(round(coverage_mean_depth * draft_positions))
    draft_remapping_mean_depth = (total_depth / draft_positions) if draft_positions else 0.0
    draft_remapping_coverage = coverage_pct(coverage_row)
    reference_length = int(draft_summary.get("selected_reference_length_bp", 0) or 0)
    if reference_length == 0:
        reference_length = infer_selected_reference_length(
            draft_summary_path,
            str(draft_summary.get("selected_reference", "")),
        )
    reference_covered_bp = int(
        draft_summary.get("reference_covered_bp", draft_summary.get("hev_span_bp", 0)) or 0
    )
    reference_mean_depth = (total_depth / reference_length) if reference_length else 0.0
    reference_coverage_breadth = (
        (100.0 * reference_covered_bp / reference_length) if reference_length else 0.0
    )

    status = draft_status
    if draft_status == "ok" and consensus_length == 0:
        status = "consensus_not_emitted"
    elif draft_status == "ok" and reference_coverage_breadth < 1.0:
        status = "low_coverage_genome"

    summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "status": status,
        "selected_reference": draft_summary.get("selected_reference", ""),
        "selected_reference_length_bp": reference_length,
        "draft_length_bp": int(draft_summary.get("draft_length_bp", 0)),
        "used_contig_count": int(draft_summary.get("used_contig_count", 0)),
        "reference_covered_bp": reference_covered_bp,
        "reference_mean_depth": round(reference_mean_depth, 2),
        "reference_coverage_breadth_pct": round(reference_coverage_breadth, 2),
        "draft_remapping_mean_depth": round(draft_remapping_mean_depth, 2),
        "draft_remapping_coverage_breadth_pct": round(draft_remapping_coverage, 2),
        "consensus_length_bp": consensus_length,
        "strongest_bitscore": float(draft_summary.get("strongest_bitscore", 0.0)),
        "hev_span_bp": int(draft_summary.get("hev_span_bp", 0)),
        "consensus_relative_path": consensus_relative_path,
        "bam_relative_path": bam_relative_path,
        "depth_relative_path": depth_relative_path,
        "coverage_relative_path": coverage_relative_path,
        "draft_relative_path": str(draft_summary.get("draft_relative_path", "")),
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
                "Status",
                "Selected reference",
                "Selected reference length bp",
                "Draft length bp",
                "Used contigs",
                "Reference covered bp",
                "Reference coverage breadth (%)",
                "HEV span bp",
                "Strongest bitscore",
                "Reference mean depth",
                "Draft remapping coverage breadth (%)",
                "Draft remapping mean depth",
                "Consensus length bp",
                "Draft FASTA",
                "Consensus FASTA",
                "BAM",
                "Depth TSV",
                "Coverage TSV",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                status,
                summary["selected_reference"],
                summary["selected_reference_length_bp"],
                summary["draft_length_bp"],
                summary["used_contig_count"],
                summary["reference_covered_bp"],
                f"{summary['reference_coverage_breadth_pct']:.2f}",
                summary["hev_span_bp"],
                f"{summary['strongest_bitscore']:.2f}",
                f"{summary['reference_mean_depth']:.2f}",
                f"{summary['draft_remapping_coverage_breadth_pct']:.2f}",
                f"{summary['draft_remapping_mean_depth']:.2f}",
                consensus_length,
                summary["draft_relative_path"],
                consensus_relative_path,
                bam_relative_path,
                depth_relative_path,
                coverage_relative_path,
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
    draft_summary_json = str(arguments["<draft_summary_json>"])
    depth_tsv = str(arguments["<depth_tsv>"])
    coverage_tsv = str(arguments["<coverage_tsv>"])
    consensus_fasta = str(arguments["<consensus_fasta>"])
    consensus_relative_path = str(arguments["<consensus_relative_path>"])
    bam_relative_path = str(arguments["<bam_relative_path>"])
    depth_relative_path = str(arguments["<depth_relative_path>"])
    coverage_relative_path = str(arguments["<coverage_relative_path>"])
    summary_json = require_option(arguments["--summary-json"], "--summary-json")
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")

    sys.exit(
        summarize_remap_metrics(
            sample_id=sample_id,
            assembler=assembler,
            draft_summary_json=draft_summary_json,
            depth_tsv=depth_tsv,
            coverage_tsv=coverage_tsv,
            consensus_fasta=consensus_fasta,
            consensus_relative_path=consensus_relative_path,
            bam_relative_path=bam_relative_path,
            depth_relative_path=depth_relative_path,
            coverage_relative_path=coverage_relative_path,
            summary_json=summary_json,
            summary_tsv=summary_tsv,
        )
    )
