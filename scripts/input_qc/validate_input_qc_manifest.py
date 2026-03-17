#!/usr/bin/env python3
"""
Validate the input-QC sample manifest and paired FASTQ entries.

Usage:
    validate_input_qc_manifest.py [options] <samples_tsv> <project_root>

Arguments:
    <samples_tsv>   Sample manifest to validate.
    <project_root>  Repository root used to resolve manifest paths.

Options:
    -o --output-tsv PATH  Write the validated manifest TSV to PATH.
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys
from typing import Iterable

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"
REQUIRED_COLUMNS = [
    "sample_id",
    "input_read1",
    "input_read2",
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


def read_rows(samples_tsv: str) -> list[dict[str, str]]:
    with pathlib.Path(samples_tsv).open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [col for col in REQUIRED_COLUMNS if col not in reader.fieldnames]
        if missing:
            raise SystemExit(
                f"Sample manifest is missing required columns: {', '.join(missing)}."
            )
        return [dict(row) for row in reader]


def validate_rows(
    rows: Iterable[dict[str, str]],
    project_root: str,
) -> list[dict[str, str]]:
    project_root_path = pathlib.Path(project_root)
    validated = []
    seen_sample_ids = set()

    for row in rows:
        sample_id = row["sample_id"].strip()
        if sample_id in seen_sample_ids:
            raise SystemExit(f"Duplicate sample_id `{sample_id}` in manifest.")
        seen_sample_ids.add(sample_id)

        read1 = project_root_path / row["input_read1"].strip()
        read2 = project_root_path / row["input_read2"].strip()

        if not read1.exists():
            raise SystemExit(f"Read 1 for `{sample_id}` was not found: `{row['input_read1']}`.")
        if not read2.exists():
            raise SystemExit(f"Read 2 for `{sample_id}` was not found: `{row['input_read2']}`.")
        if not read1.is_file():
            raise SystemExit(f"Read 1 for `{sample_id}` is not a file: `{row['input_read1']}`.")
        if not read2.is_file():
            raise SystemExit(f"Read 2 for `{sample_id}` is not a file: `{row['input_read2']}`.")

        validated.append({key: value.strip() for key, value in row.items()})

    logger.info(f"Validated {len(validated)} samples from the manifest.")
    return validated


def write_rows(output_tsv: str, rows: list[dict[str, str]]) -> None:
    if not rows:
        raise SystemExit("Validated manifest is empty.")

    fieldnames = list(rows[0].keys())
    with pathlib.Path(output_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def validate_input_qc_manifest(
    samples_tsv: str,
    project_root: str,
    output_tsv: str,
) -> int:
    rows = read_rows(samples_tsv)
    validated = validate_rows(rows, project_root)
    write_rows(output_tsv, validated)
    logger.info(f"Wrote validated manifest to `{output_tsv}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    samples_tsv = str(arguments["<samples_tsv>"])
    project_root = str(arguments["<project_root>"])
    output_tsv = require_option(arguments["--output-tsv"], "--output-tsv")

    sys.exit(
        validate_input_qc_manifest(
            samples_tsv=samples_tsv,
            project_root=project_root,
            output_tsv=output_tsv,
        )
    )
