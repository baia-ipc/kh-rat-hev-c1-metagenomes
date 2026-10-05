#!/usr/bin/env python3
"""
Download a tree reference sequence directly to flat directory structure.

Usage:
    download_tree_reference_flat.py [options] <accession> <output_root>
        <relative_root>

Arguments:
    <accession>       NCBI nucleotide accession to download.
    <output_root>     Directory where refdata is stored.
    <relative_root>   Repository-relative refdata root.

Options:
    -r --reference-id ID  Compound reference ID (e.g., accession/country/host/year/genotype).
    -o --meta-json PATH   Write download metadata JSON to PATH.
    -f --force            Redownload even if the target file exists.
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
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


def download_file(url: str, output_path: pathlib.Path, force: bool) -> None:
    if output_path.exists() and not force:
        logger.info(f"File `{output_path}` already exists. Skipping download.")
        return

    logger.info(f"Downloading from `{url}`")
    try:
        req = urllib.request.Request(url)
        req.add_header("User-Agent", "HEV-C1-Pipeline/0.1.0 (+https://github.com/baia-ipc/kh-rat-hev-c1-metagenomes)")
        with urllib.request.urlopen(req) as response:
            output_path.parent.mkdir(parents=True, exist_ok=True)
            with output_path.open("wb") as handle:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
        logger.info(f"Downloaded to `{output_path}`")
    except urllib.error.HTTPError as e:
        raise SystemExit(
            f"Failed to download nucleotide accession `{accession}`: "
            f"{e.__class__.__name__}: {e.reason}"
        )


def main() -> None:
    args = docopt(__doc__, version=f"download_tree_reference_flat.py {VERSION}")
    set_logger(args["--verbose"], args["--quiet"])

    accession = args["<accession>"]
    output_root = pathlib.Path(args["<output_root>"])
    relative_root = args["<relative_root>"]
    meta_json = require_option(args["--meta-json"], "--meta-json")
    force = args["--force"]

    # Parse --reference-id from sys.argv if present
    reference_id = accession
    for i, arg in enumerate(sys.argv):
        if arg == "--reference-id" and i + 1 < len(sys.argv):
            reference_id = sys.argv[i + 1]
            break

    logger.info(f"Downloading nucleotide accession `{accession}`")
    logger.info(f"Using reference_id: `{reference_id}`")

    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id={accession}&rettype=fasta&retmode=text"
    output_path = output_root / f"{accession}.fasta"

    download_file(url, output_path, force)

    checksum = sha256sum(output_path)
    file_size = output_path.stat().st_size

    local_relative_path = f"{relative_root}/{accession}.fasta"
    metadata = {
        "reference_id": reference_id,
        "organism": "",
        "accession": accession,
        "accession_kind": "nucleotide",
        "intended_use": "tree_reference",
        "local_relative_path": local_relative_path,
        "source_url_or_mechanism": url,
        "checksum": checksum,
        "file_size": file_size,
        "downloaded": True,
    }

    meta_path = pathlib.Path(meta_json)
    with meta_path.open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2)

    logger.info(f"Download metadata for `{accession}` written to `{meta_json}`")


if __name__ == "__main__":
    main()
