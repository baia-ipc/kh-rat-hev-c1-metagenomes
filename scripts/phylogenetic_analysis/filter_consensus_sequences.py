#!/usr/bin/env python3
"""
Filter consensus sequences by quality metrics for phylogenetic analysis.

Usage:
    filter_consensus_sequences.py [options] <selected_candidates_tsv> <runtime_root>

Arguments:
    <selected_candidates_tsv>  Selected candidates TSV from assembly stage.
    <runtime_root>             Run root to resolve relative paths.

Options:
    -o --output-fasta PATH       Write filtered consensus FASTA to PATH.
    -s --selection-summary PATH  Write selection summary TSV to PATH.
    --min-depth DEPTH            Minimum mean depth (default: 50).
    --max-n-pct PCT              Maximum N content percentage (default: 5).
    --min-coverage-pct PCT       Minimum coverage breadth percentage (default: 90).
    -v --verbose                 Enable verbose logging.
    -q --quiet                   Suppress log output.
    -V --version                 Show the script version and exit.
    -h --help                    Show this help message and exit.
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
    if value:
        return value
    raise SystemExit(f"Missing required option `{option_name}`.")


def resolve(runtime_root: pathlib.Path, rel_path: str) -> pathlib.Path:
    """Resolve a relative path, with fallback to results/consensus/ if not found."""
    primary = (runtime_root / rel_path).resolve()
    if primary.exists():
        return primary

    # Fallback: try results/consensus/ directory with just the filename
    filename = pathlib.Path(rel_path).name
    fallback = runtime_root / "results" / "consensus" / filename
    if fallback.exists():
        logger.debug(f"Using fallback path for {filename}: {fallback}")
        return fallback.resolve()

    # Return primary even if not found (will raise error later with better context)
    return primary


def fasta_length_and_n_content(fasta_path: pathlib.Path) -> tuple[int, int]:
    """Return (length, N_count) from FASTA file."""
    if not fasta_path.exists() or fasta_path.stat().st_size == 0:
        return (0, 0)

    total_length = 0
    n_count = 0

    with fasta_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            seq = line.strip().upper()
            total_length += len(seq)
            n_count += seq.count("N")

    return (total_length, n_count)


def n_content_percentage(fasta_path: pathlib.Path) -> float:
    """Return percentage of N in FASTA sequence."""
    length, n_count = fasta_length_and_n_content(fasta_path)
    if length == 0:
        return 100.0
    return (100.0 * n_count) / length


def float_from_row(row: dict[str, str], key: str) -> float:
    """Extract float value from TSV row, default to 0."""
    raw = row.get(key, "").strip()
    if not raw or raw.lower() == "nan":
        return 0.0
    try:
        return float(raw)
    except ValueError:
        return 0.0


def read_selected_candidates(
    tsv_path: pathlib.Path,
    runtime_root: pathlib.Path,
) -> list[dict]:
    """Read selected candidates TSV and resolve consensus paths."""
    candidates = []

    with tsv_path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return []

        for row in reader:
            if not row.get("Sample"):
                continue

            consensus_rel = row.get("Consensus FASTA", "").strip()
            if not consensus_rel:
                continue

            try:
                consensus_path = resolve(runtime_root, consensus_rel)
            except Exception as e:
                logger.warning(f"Could not resolve consensus path for {row.get('Sample')}: {e}")
                continue

            candidates.append({
                "sample_id": row.get("Sample", "").strip(),
                "assembler": row.get("Assembler", "").strip(),
                "status": row.get("Status", "").strip(),
                "reference_mean_depth": float_from_row(row, "Reference mean depth"),
                "reference_coverage_breadth_pct": float_from_row(row, "Reference coverage breadth (%)"),
                "consensus_path": consensus_path,
            })

    return candidates


def filter_consensus_sequences(
    selected_candidates_tsv: str,
    runtime_root: str,
    output_fasta: str | None,
    selection_summary: str | None,
    min_depth: float,
    max_n_pct: float,
    min_coverage_pct: float,
) -> int:
    """Filter consensus sequences by quality metrics."""

    runtime_root_path = pathlib.Path(runtime_root)
    tsv_path = pathlib.Path(selected_candidates_tsv)

    if not tsv_path.exists():
        logger.error(f"Selected candidates TSV not found: {tsv_path}")
        return 1

    candidates = read_selected_candidates(tsv_path, runtime_root_path)
    logger.info(f"Read {len(candidates)} selected candidates")

    # Filter candidates by quality metrics
    filtered = []
    summary_rows = []

    for candidate in candidates:
        sample_id = candidate["sample_id"]
        consensus_path = candidate["consensus_path"]
        depth = candidate["reference_mean_depth"]
        coverage = candidate["reference_coverage_breadth_pct"]

        # Check if consensus file exists
        if not consensus_path.exists():
            logger.warning(f"{sample_id}: Consensus file not found: {consensus_path}")
            summary_rows.append({
                "sample_id": sample_id,
                "assembler": candidate["assembler"],
                "status": "consensus_not_found",
                "depth": depth,
                "coverage_pct": coverage,
                "n_content_pct": None,
                "pass_filter": False,
                "reason": "Consensus file not found",
            })
            continue

        # Calculate N content
        n_pct = n_content_percentage(consensus_path)

        # Check filters
        pass_depth = depth >= min_depth
        pass_n = n_pct <= max_n_pct
        pass_coverage = coverage >= min_coverage_pct
        pass_all = pass_depth and pass_n and pass_coverage

        # Build reason if failed
        reasons = []
        if not pass_depth:
            reasons.append(f"depth {depth:.1f}x < {min_depth}")
        if not pass_n:
            reasons.append(f"N% {n_pct:.1f} > {max_n_pct}")
        if not pass_coverage:
            reasons.append(f"coverage {coverage:.1f}% < {min_coverage_pct}")

        reason = "; ".join(reasons) if reasons else "Pass"

        summary_rows.append({
            "sample_id": sample_id,
            "assembler": candidate["assembler"],
            "status": candidate["status"],
            "depth": depth,
            "coverage_pct": coverage,
            "n_content_pct": n_pct,
            "pass_filter": pass_all,
            "reason": reason,
        })

        if pass_all:
            filtered.append(candidate)
            logger.info(
                f"{sample_id}: PASS (depth={depth:.1f}x, coverage={coverage:.1f}%, N%={n_pct:.1f})"
            )
        else:
            logger.info(f"{sample_id}: FAIL - {reason}")

    logger.info(f"Filtered: {len(filtered)} / {len(candidates)} consensus sequences pass criteria")

    # Write filtered FASTA
    if output_fasta:
        output_path = pathlib.Path(output_fasta)
        with output_path.open("w", encoding="utf-8") as out_handle:
            for candidate in filtered:
                consensus_path = candidate["consensus_path"]
                with consensus_path.open("r", encoding="utf-8") as in_handle:
                    for line in in_handle:
                        out_handle.write(line)
        logger.info(f"Wrote filtered consensus FASTA to {output_path}")

    # Write selection summary
    if selection_summary:
        summary_path = pathlib.Path(selection_summary)
        with summary_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=[
                    "Sample ID",
                    "Assembler",
                    "Status",
                    "Depth (x)",
                    "Coverage (%)",
                    "N Content (%)",
                    "Pass Filter",
                    "Reason",
                ],
                delimiter="\t",
            )
            writer.writeheader()
            for row in summary_rows:
                n_pct = row["n_content_pct"]
                writer.writerow({
                    "Sample ID": row["sample_id"],
                    "Assembler": row["assembler"],
                    "Status": row["status"],
                    "Depth (x)": f"{row['depth']:.1f}",
                    "Coverage (%)": f"{row['coverage_pct']:.1f}",
                    "N Content (%)": f"{n_pct:.1f}" if n_pct is not None else "N/A",
                    "Pass Filter": "Yes" if row["pass_filter"] else "No",
                    "Reason": row["reason"],
                })
        logger.info(f"Wrote selection summary to {summary_path}")

    return 0


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    selected_candidates_tsv = args["<selected_candidates_tsv>"]
    runtime_root = args["<runtime_root>"]
    output_fasta = args.get("--output-fasta")
    selection_summary = args.get("--selection-summary")

    min_depth = float(args.get("--min-depth", 50))
    max_n_pct = float(args.get("--max-n-pct", 5))
    min_coverage_pct = float(args.get("--min-coverage-pct", 90))

    return filter_consensus_sequences(
        selected_candidates_tsv,
        runtime_root,
        output_fasta,
        selection_summary,
        min_depth,
        max_n_pct,
        min_coverage_pct,
    )


if __name__ == "__main__":
    sys.exit(main())
