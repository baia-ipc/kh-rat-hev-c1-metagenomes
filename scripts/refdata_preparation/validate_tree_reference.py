#!/usr/bin/env python3
"""
Validate one downloaded tree reference asset without genotype-specific constraints.

Usage:
    validate_tree_reference.py [options] <download_meta> <runtime_root>

Arguments:
    <download_meta>  Download metadata JSON emitted by a download script.
    <runtime_root>   Run root used to resolve relative file paths.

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
    if sequence_length < 1000:
        raise SystemExit(
            f"Nucleotide reference `{metadata['accession']}` has sequence "
            f"length {sequence_length}, which is too short (minimum 1000 bp)."
        )
    logger.info(
        f"Nucleotide reference `{metadata['accession']}` validated "
        f"(length: {sequence_length} bp)"
    )


def build_validation_record(
    metadata: dict[str, Any],
    target_path: pathlib.Path,
    checksum: str,
) -> dict[str, Any]:
    return {
        "reference_id": metadata["reference_id"],
        "organism": metadata["organism"],
        "accession": metadata["accession"],
        "accession_kind": metadata["accession_kind"],
        "intended_use": metadata["intended_use"],
        "notes": metadata.get("notes", ""),
        "asset_path": str(target_path.relative_to(target_path.parent.parent.parent)),
        "file_checksum": checksum,
    }


def main() -> None:
    args = docopt(__doc__, version=f"validate_tree_reference.py {VERSION}")
    set_logger(args["--verbose"], args["--quiet"])

    download_meta_path = pathlib.Path(args["<download_meta>"])
    runtime_root = pathlib.Path(args["<runtime_root>"])
    record_json = require_option(args["--record-json"], "--record-json")

    with download_meta_path.open("r", encoding="utf-8") as handle:
        metadata = json.load(handle)

    asset_path = runtime_root / metadata["asset_path"]
    if not asset_path.exists():
        raise SystemExit(
            f"Asset path `{asset_path}` for accession `{metadata['accession']}` "
            "does not exist."
        )

    logger.info(
        f"Validating reference `{metadata['reference_id']}` "
        f"({metadata['accession']})"
    )
    validate_nucleotide(metadata, asset_path)
    checksum = sha256sum(asset_path)

    record = build_validation_record(metadata, asset_path, checksum)
    record_path = pathlib.Path(record_json)
    with record_path.open("w", encoding="utf-8") as handle:
        json.dump(record, handle, indent=2)

    logger.info(
        f"Validation record for `{metadata['reference_id']}` "
        f"({metadata['accession']}) written to `{record_json}`"
    )


if __name__ == "__main__":
    main()
