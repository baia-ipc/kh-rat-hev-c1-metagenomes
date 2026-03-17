#!/usr/bin/env python3
"""
Validate one downloaded reference asset and emit a validation record.

Usage:
    validate_reference.py [options] <download_meta> <project_root>

Arguments:
    <download_meta>  Download metadata JSON emitted by a download script.
    <project_root>   Repository root used to resolve relative file paths.

Options:
    -o --record-json PATH  Write the validation JSON record to PATH.
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import pathlib
import sys
from typing import Any

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"
HEV_C1_MIN_LENGTH = 6000
HEV_C1_MAX_LENGTH = 8000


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


def sha256sum(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate_nucleotide(
    metadata: dict[str, Any],
    target_path: pathlib.Path,
) -> None:
    header = None
    sequence_length = 0
    with target_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is None:
                    header = line
                continue
            sequence_length += len(line)

    if header is None:
        raise SystemExit(
            f"Nucleotide reference `{metadata['accession']}` does not "
            "contain a FASTA header."
        )
    if metadata["accession"] not in header:
        raise SystemExit(
            f"Nucleotide reference `{metadata['accession']}` FASTA header "
            "does not contain the accession."
        )
    if not (HEV_C1_MIN_LENGTH <= sequence_length <= HEV_C1_MAX_LENGTH):
        raise SystemExit(
            f"Nucleotide reference `{metadata['accession']}` has sequence "
            f"length {sequence_length}, outside the expected HEV-C1 range "
            f"[{HEV_C1_MIN_LENGTH}, {HEV_C1_MAX_LENGTH}]."
        )


def validate_genome_assembly(
    metadata: dict[str, Any],
    target_path: pathlib.Path,
) -> None:
    if target_path.suffix != ".gz":
        raise SystemExit(
            f"Genome assembly `{metadata['accession']}` is expected to be a "
            f"gzipped FASTA, found `{target_path.name}`."
        )

    first_nonempty = None
    with gzip.open(target_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line:
                first_nonempty = line
                break

    if first_nonempty is None:
        raise SystemExit(f"Genome assembly `{metadata['accession']}` is empty.")
    if not first_nonempty.startswith(">"):
        raise SystemExit(
            f"Genome assembly `{metadata['accession']}` does not start with "
            "a FASTA header."
        )
    if metadata["accession"] not in metadata["source_url_or_mechanism"]:
        raise SystemExit(
            f"Genome assembly `{metadata['accession']}` provenance URL does "
            f"not contain the accession: "
            f"`{metadata['source_url_or_mechanism']}`."
        )


def build_validation_record(
    metadata: dict[str, Any],
    target_path: pathlib.Path,
) -> dict[str, Any]:
    return {
        "reference_id": metadata["reference_id"],
        "organism": metadata["organism"],
        "accession": metadata["accession"],
        "accession_kind": metadata["accession_kind"],
        "local_relative_path": metadata["local_relative_path"],
        "source_url_or_mechanism": metadata["source_url_or_mechanism"],
        "checksum": sha256sum(target_path),
        "file_size": target_path.stat().st_size,
        "validation_status": "validated",
    }


def validate_reference_asset(
    download_meta: str,
    project_root: str,
    record_json: str,
) -> int:
    metadata = json.loads(pathlib.Path(download_meta).read_text("utf-8"))
    target_path = pathlib.Path(project_root) / metadata["local_relative_path"]

    if not target_path.exists():
        raise SystemExit(
            f"Downloaded reference file for `{metadata['accession']}` was not "
            f"found at `{metadata['local_relative_path']}`."
        )

    if metadata["accession_kind"] == "nucleotide":
        validate_nucleotide(metadata, target_path)
    elif metadata["accession_kind"] == "genome_assembly":
        validate_genome_assembly(metadata, target_path)
    else:
        raise SystemExit(
            f"Unsupported accession_kind `{metadata['accession_kind']}` for "
            f"`{metadata['accession']}`."
        )

    record = build_validation_record(metadata, target_path)
    record_path = pathlib.Path(record_json)
    record_path.write_text(
        json.dumps(record, indent=2) + "\n",
        encoding="utf-8",
    )
    logger.info(f"Wrote validation record to `{record_path}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    download_meta = str(arguments["<download_meta>"])
    project_root = str(arguments["<project_root>"])
    record_json = require_option(arguments["--record-json"], "--record-json")

    sys.exit(
        validate_reference_asset(
            download_meta=download_meta,
            project_root=project_root,
            record_json=record_json,
        )
    )
