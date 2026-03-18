#!/usr/bin/env python3
"""
Validate the trimmed-read inputs required for host depletion.

Usage:
    validate_host_depletion_inputs.py [options] <samples_tsv> <project_root>
        <trimmed_dir> <input_qc_metrics_dir>

Arguments:
    <samples_tsv>            Sample manifest to validate.
    <project_root>           Repository root used to resolve manifest paths.
    <trimmed_dir>            Repository-relative trimmed-read directory.
    <input_qc_metrics_dir>   Repository-relative input-QC metrics directory.

Options:
    -o --output-tsv PATH     Write the validated manifest TSV to PATH.
    -v --verbose             Enable verbose logging.
    -q --quiet               Suppress log output.
    -V --version             Show the script version and exit.
    -h --help                Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys
from typing import Iterable

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"
REQUIRED_COLUMNS = ["sample_id"]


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
        missing = [column for column in REQUIRED_COLUMNS if column not in reader.fieldnames]
        if missing:
            raise SystemExit(
                f"Sample manifest is missing required columns: {', '.join(missing)}."
            )
        return [dict(row) for row in reader]


def expected_paths(
    sample_id: str,
    trimmed_dir: str,
    input_qc_metrics_dir: str,
) -> dict[str, str]:
    return {
        "trimmed_read1": f"{trimmed_dir}/{sample_id}.R1.trimmed.fastq.gz",
        "trimmed_read2": f"{trimmed_dir}/{sample_id}.R2.trimmed.fastq.gz",
        "fastp_json": f"{input_qc_metrics_dir}/{sample_id}.fastp.json",
    }


def validate_rows(
    rows: Iterable[dict[str, str]],
    project_root: str,
    trimmed_dir: str,
    input_qc_metrics_dir: str,
) -> list[dict[str, str]]:
    project_root_path = pathlib.Path(project_root)
    validated: list[dict[str, str]] = []
    seen_sample_ids: set[str] = set()

    for row in rows:
        sample_id = row["sample_id"].strip()
        if sample_id in seen_sample_ids:
            raise SystemExit(f"Duplicate sample_id `{sample_id}` in manifest.")
        seen_sample_ids.add(sample_id)

        rel_paths = expected_paths(sample_id, trimmed_dir, input_qc_metrics_dir)
        for field_name, rel_path in rel_paths.items():
            path = project_root_path / rel_path
            if not path.exists():
                raise SystemExit(
                    f"Required host-depletion input `{field_name}` for `{sample_id}` "
                    f"was not found: `{rel_path}`."
                )
            if not path.is_file():
                raise SystemExit(
                    f"Required host-depletion input `{field_name}` for `{sample_id}` "
                    f"is not a file: `{rel_path}`."
                )

        validated.append(
            {
                "sample_id": sample_id,
                **rel_paths,
            }
        )

    logger.info(f"Validated {len(validated)} samples for host depletion.")
    return validated


def write_rows(output_tsv: str, rows: list[dict[str, str]]) -> None:
    if not rows:
        raise SystemExit("Validated host-depletion manifest is empty.")

    fieldnames = list(rows[0].keys())
    with pathlib.Path(output_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def validate_host_depletion_inputs(
    samples_tsv: str,
    project_root: str,
    trimmed_dir: str,
    input_qc_metrics_dir: str,
    output_tsv: str,
) -> int:
    rows = read_rows(samples_tsv)
    validated_rows = validate_rows(
        rows=rows,
        project_root=project_root,
        trimmed_dir=trimmed_dir,
        input_qc_metrics_dir=input_qc_metrics_dir,
    )
    write_rows(output_tsv, validated_rows)
    logger.info(f"Wrote validated host-depletion manifest to `{output_tsv}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    samples_tsv = str(arguments["<samples_tsv>"])
    project_root = str(arguments["<project_root>"])
    trimmed_dir = str(arguments["<trimmed_dir>"])
    input_qc_metrics_dir = str(arguments["<input_qc_metrics_dir>"])
    output_tsv = require_option(arguments["--output-tsv"], "--output-tsv")

    sys.exit(
        validate_host_depletion_inputs(
            samples_tsv=samples_tsv,
            project_root=project_root,
            trimmed_dir=trimmed_dir,
            input_qc_metrics_dir=input_qc_metrics_dir,
            output_tsv=output_tsv,
        )
    )
