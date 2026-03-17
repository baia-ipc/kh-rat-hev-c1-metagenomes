#!/usr/bin/env python3
"""
Download one nucleotide reference and emit download metadata.

Usage:
    download_nucleotide_reference.py [options] <reference_id> <organism>
        <accession> <accession_kind> <intended_use> <output_root>
        <relative_root>

Arguments:
    <reference_id>    Manifest reference identifier.
    <organism>        Reference organism name.
    <accession>       NCBI nucleotide accession to download.
    <accession_kind>  Reference kind, expected to be `nucleotide`.
    <intended_use>    Intended downstream use label.
    <output_root>     Directory where refdata is stored.
    <relative_root>   Repository-relative refdata root.

Options:
    -o --meta-json PATH  Write download metadata JSON to PATH.
    -f --force           Redownload even if the target file exists.
    -v --verbose         Enable verbose logging.
    -q --quiet           Suppress log output.
    -V --version         Show the script version and exit.
    -h --help            Show this help message and exit.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import shutil
import sys
import urllib.error
import urllib.request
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


def download_file(url: str, target_path: pathlib.Path) -> None:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "hev-c1-refdata-prep/1.0"},
    )
    with urllib.request.urlopen(request) as response:
        with target_path.open("wb") as handle:
            shutil.copyfileobj(response, handle)


def build_metadata(
    reference_id: str,
    organism: str,
    accession: str,
    accession_kind: str,
    intended_use: str,
    relative_root: str,
    target_dir_name: str,
    target_file: pathlib.Path,
    source_url: str,
    downloaded: bool,
) -> dict[str, Any]:
    return {
        "reference_id": reference_id,
        "organism": organism,
        "accession": accession,
        "accession_kind": accession_kind,
        "intended_use": intended_use,
        "local_relative_path": str(
            pathlib.Path(relative_root) / target_dir_name / target_file.name
        ),
        "source_url_or_mechanism": source_url,
        "checksum": sha256sum(target_file),
        "file_size": target_file.stat().st_size,
        "downloaded": downloaded,
    }


def download_nucleotide_reference(
    reference_id: str,
    organism: str,
    accession: str,
    accession_kind: str,
    intended_use: str,
    output_root: str,
    relative_root: str,
    meta_json: str,
    force: bool,
) -> int:
    output_root_path = pathlib.Path(output_root)
    target_dir_name = reference_id
    target_dir = output_root_path / target_dir_name
    target_dir.mkdir(parents=True, exist_ok=True)

    target_file = target_dir / f"{accession}.fasta"
    tmp_file = target_file.with_suffix(f"{target_file.suffix}.tmp")
    source_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nucleotide&id={accession}&rettype=fasta&retmode=text"
    )

    downloaded = False
    if force or not target_file.exists() or target_file.stat().st_size == 0:
        logger.info(f"Downloading nucleotide accession `{accession}`.")
        try:
            download_file(source_url, tmp_file)
        except urllib.error.URLError as exc:
            raise SystemExit(
                f"Failed to download nucleotide accession `{accession}`: "
                f"{exc}"
            ) from exc
        tmp_file.replace(target_file)
        downloaded = True
    else:
        logger.info(
            f"Reusing existing nucleotide reference for `{accession}` at "
            f"`{target_file}`."
        )

    metadata = build_metadata(
        reference_id=reference_id,
        organism=organism,
        accession=accession,
        accession_kind=accession_kind,
        intended_use=intended_use,
        relative_root=relative_root,
        target_dir_name=target_dir_name,
        target_file=target_file,
        source_url=source_url,
        downloaded=downloaded,
    )

    meta_json_path = pathlib.Path(meta_json)
    meta_json_path.write_text(
        json.dumps(metadata, indent=2) + "\n",
        encoding="utf-8",
    )
    logger.info(f"Wrote download metadata to `{meta_json_path}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    reference_id = str(arguments["<reference_id>"])
    organism = str(arguments["<organism>"])
    accession = str(arguments["<accession>"])
    accession_kind = str(arguments["<accession_kind>"])
    intended_use = str(arguments["<intended_use>"])
    output_root = str(arguments["<output_root>"])
    relative_root = str(arguments["<relative_root>"])
    meta_json = require_option(arguments["--meta-json"], "--meta-json")
    force = bool(arguments["--force"])

    sys.exit(
        download_nucleotide_reference(
            reference_id=reference_id,
            organism=organism,
            accession=accession,
            accession_kind=accession_kind,
            intended_use=intended_use,
            output_root=output_root,
            relative_root=relative_root,
            meta_json=meta_json,
            force=force,
        )
    )
