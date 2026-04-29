#!/usr/bin/env python3
"""
Validate the inputs required for taxonomy, assembly, and consensus recovery.

Usage:
    validate_taxonomy_assembly_inputs.py [options] <samples_tsv> <runtime_root>
        <clean_reads_dir> <trimmed_dir>

Arguments:
    <samples_tsv>       Sample manifest to validate.
    <runtime_root>      Run root used to resolve manifest paths.
    <clean_reads_dir>   Run-relative human-depleted read directory.
    <trimmed_dir>       Run-relative trimmed-read directory.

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
    clean_reads_dir: str,
    trimmed_dir: str,
) -> dict[str, str]:
    return {
        "clean_read1": f"{clean_reads_dir}/human/{sample_id}.human.nonhost.R1.fastq.gz",
        "clean_read2": f"{clean_reads_dir}/human/{sample_id}.human.nonhost.R2.fastq.gz",
        "trimmed_read1": f"{trimmed_dir}/{sample_id}.R1.trimmed.fastq.gz",
        "trimmed_read2": f"{trimmed_dir}/{sample_id}.R2.trimmed.fastq.gz",
    }


def validate_rows(
    rows: Iterable[dict[str, str]],
    runtime_root: str,
    clean_reads_dir: str,
    trimmed_dir: str,
) -> list[dict[str, str]]:
    runtime_root_path = pathlib.Path(runtime_root)
    validated: list[dict[str, str]] = []
    seen_sample_ids: set[str] = set()

    for row in rows:
        sample_id = row["sample_id"].strip()
        if sample_id in seen_sample_ids:
            raise SystemExit(f"Duplicate sample_id `{sample_id}` in manifest.")
        seen_sample_ids.add(sample_id)

        rel_paths = expected_paths(sample_id, clean_reads_dir, trimmed_dir)
        for field_name, rel_path in rel_paths.items():
            path = runtime_root_path / rel_path
            if not path.exists():
                raise SystemExit(
                    f"Required taxonomy-assembly input `{field_name}` for "
                    f"`{sample_id}` was not found: `{rel_path}`."
                )
            if not path.is_file():
                raise SystemExit(
                    f"Required taxonomy-assembly input `{field_name}` for "
                    f"`{sample_id}` is not a file: `{rel_path}`."
                )

        validated.append({"sample_id": sample_id, **rel_paths})

    logger.info(f"Validated {len(validated)} samples for taxonomy assembly.")
    return validated


def write_rows(output_tsv: str, rows: list[dict[str, str]]) -> None:
    if not rows:
        raise SystemExit("Validated taxonomy-assembly manifest is empty.")

    fieldnames = list(rows[0].keys())
    with pathlib.Path(output_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def validate_taxonomy_assembly_inputs(
    samples_tsv: str,
    runtime_root: str,
    clean_reads_dir: str,
    trimmed_dir: str,
    output_tsv: str,
) -> int:
    rows = read_rows(samples_tsv)
    validated_rows = validate_rows(
        rows=rows,
        runtime_root=runtime_root,
        clean_reads_dir=clean_reads_dir,
        trimmed_dir=trimmed_dir,
    )
    write_rows(output_tsv, validated_rows)
    logger.info(f"Wrote validated taxonomy-assembly manifest to `{output_tsv}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    samples_tsv = str(arguments["<samples_tsv>"])
    runtime_root = str(arguments["<runtime_root>"])
    clean_reads_dir = str(arguments["<clean_reads_dir>"])
    trimmed_dir = str(arguments["<trimmed_dir>"])
    output_tsv = require_option(arguments["--output-tsv"], "--output-tsv")

    sys.exit(
        validate_taxonomy_assembly_inputs(
            samples_tsv=samples_tsv,
            runtime_root=runtime_root,
            clean_reads_dir=clean_reads_dir,
            trimmed_dir=trimmed_dir,
            output_tsv=output_tsv,
        )
    )
