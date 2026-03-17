#!/usr/bin/env python3
"""
Aggregate validation records into a refdata inventory table.

Usage:
    emit_refdata_inventory.py [options] <record_json>...

Arguments:
    <record_json>  Validation JSON record to include in the inventory.

Options:
    -o --output-tsv PATH  Write the inventory TSV to PATH.
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
from typing import Any

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"
FIELDNAMES = [
    "reference_id",
    "organism",
    "accession",
    "accession_kind",
    "local_relative_path",
    "source_url_or_mechanism",
    "checksum",
    "file_size",
    "validation_status",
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


def load_record(record_path: str) -> dict[str, Any]:
    return json.loads(pathlib.Path(record_path).read_text(encoding="utf-8"))


def emit_refdata_inventory(
    record_jsons: list[str],
    output_tsv: str,
) -> int:
    records = [load_record(record_path) for record_path in record_jsons]
    records.sort(key=lambda row: (row["reference_id"], row["accession"]))

    output_path = pathlib.Path(output_tsv)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for row in records:
            writer.writerow({field: row[field] for field in FIELDNAMES})

    logger.info(
        f"Wrote refdata inventory with {len(records)} records to "
        f"`{output_path}`."
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    record_jsons = [str(path) for path in arguments["<record_json>"]]
    output_tsv = require_option(arguments["--output-tsv"], "--output-tsv")

    sys.exit(
        emit_refdata_inventory(
            record_jsons=record_jsons,
            output_tsv=output_tsv,
        )
    )
