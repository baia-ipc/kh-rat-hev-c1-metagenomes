#!/usr/bin/env python3
"""
Summarize one host-depletion filtering stage for one sample.

Usage:
    summarize_host_filter_stage.py [options] <sample_id> <stage_label>
        <reference_id> <reference_organism> <audit_bam> <total_records>
        <retained_records>

Arguments:
    <sample_id>            Sample identifier.
    <stage_label>          Stage label, for example `rat` or `human`.
    <reference_id>         Reference identifier used for the stage.
    <reference_organism>   Reference organism name.
    <audit_bam>            Sorted BAM retained for audit.
    <total_records>        Total primary alignment records for the stage.
    <retained_records>     Primary records retained as non-host after filtering.

Options:
    -o --output-json PATH  Write the stage summary JSON to PATH.
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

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


def pct(numerator: int, denominator: int) -> float:
    if denominator == 0:
        return 0.0
    return 100.0 * numerator / denominator


def summarize_host_filter_stage(
    sample_id: str,
    stage_label: str,
    reference_id: str,
    reference_organism: str,
    audit_bam: str,
    total_records: str,
    retained_records: str,
    output_json: str,
) -> int:
    total_read_records = int(total_records)
    retained_read_records = int(retained_records)
    removed_read_records = total_read_records - retained_read_records

    total_pairs = total_read_records // 2
    retained_pairs = retained_read_records // 2
    removed_pairs = removed_read_records // 2

    payload = {
        "sample_id": sample_id,
        "stage_label": stage_label,
        "reference_id": reference_id,
        "reference_organism": reference_organism,
        "audit_bam": pathlib.Path(audit_bam).name,
        "input_read_records": total_read_records,
        "retained_read_records": retained_read_records,
        "removed_read_records": removed_read_records,
        "input_pairs": total_pairs,
        "retained_pairs": retained_pairs,
        "removed_pairs": removed_pairs,
        "retained_pct": round(pct(retained_pairs, total_pairs), 4),
        "removed_pct": round(pct(removed_pairs, total_pairs), 4),
    }

    pathlib.Path(output_json).write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    logger.info(f"Wrote stage summary JSON to `{output_json}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sample_id = str(arguments["<sample_id>"])
    stage_label = str(arguments["<stage_label>"])
    reference_id = str(arguments["<reference_id>"])
    reference_organism = str(arguments["<reference_organism>"])
    audit_bam = str(arguments["<audit_bam>"])
    total_records = str(arguments["<total_records>"])
    retained_records = str(arguments["<retained_records>"])
    output_json = require_option(arguments["--output-json"], "--output-json")

    sys.exit(
        summarize_host_filter_stage(
            sample_id=sample_id,
            stage_label=stage_label,
            reference_id=reference_id,
            reference_organism=reference_organism,
            audit_bam=audit_bam,
            total_records=total_records,
            retained_records=retained_records,
            output_json=output_json,
        )
    )
