#!/usr/bin/env python3
"""
Fetch one nucleotide accession in GenBank format and stage it for downstream use.

Usage:
    fetch_reference_genbank.py [options] <accession> <cached_genbank> <output_genbank>

Arguments:
    <accession>        NCBI nucleotide accession to download (e.g. NC_038504.1).
    <cached_genbank>   Run-relative path of the cached GenBank file. Reused when
                       present, non-empty, and `--force` is not given.
    <output_genbank>   Workdir-relative path where the GenBank file should be
                       written so the Nextflow process can stage and publish it.

Options:
    -f --force         Redownload even if the cached file exists.
    -v --verbose       Enable verbose logging.
    -q --quiet         Suppress log output.
    -V --version       Show the script version and exit.
    -h --help          Show this help message and exit.
"""

from __future__ import annotations

import pathlib
import shutil
import sys
import urllib.error
import urllib.request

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


def download_genbank(accession: str, target_path: pathlib.Path) -> None:
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nucleotide&id={accession}&rettype=gb&retmode=text"
    )
    request = urllib.request.Request(
        url, headers={"User-Agent": "hev-c1-annotation/1.0"}
    )
    tmp_path = target_path.with_suffix(target_path.suffix + ".tmp")
    try:
        with urllib.request.urlopen(request) as response:
            with tmp_path.open("wb") as handle:
                shutil.copyfileobj(response, handle)
    except urllib.error.URLError as exc:
        raise SystemExit(
            f"Failed to download GenBank for accession `{accession}`: {exc}"
        ) from exc
    if tmp_path.stat().st_size == 0:
        raise SystemExit(
            f"Downloaded GenBank for `{accession}` is empty; aborting."
        )
    tmp_path.replace(target_path)


def fetch_reference_genbank(
    accession: str,
    cached_genbank: str,
    output_genbank: str,
    force: bool,
) -> int:
    cached_path = pathlib.Path(cached_genbank)
    output_path = pathlib.Path(output_genbank)

    cached_ok = cached_path.is_file() and cached_path.stat().st_size > 0
    if cached_ok and not force:
        logger.info(
            f"Reusing cached GenBank for `{accession}` at `{cached_path}`."
        )
        shutil.copy2(cached_path, output_path)
        return 0

    cached_path.parent.mkdir(parents=True, exist_ok=True)
    logger.info(f"Downloading GenBank for accession `{accession}`.")
    download_genbank(accession, cached_path)
    shutil.copy2(cached_path, output_path)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sys.exit(
        fetch_reference_genbank(
            accession=str(arguments["<accession>"]),
            cached_genbank=str(arguments["<cached_genbank>"]),
            output_genbank=str(arguments["<output_genbank>"]),
            force=bool(arguments["--force"]),
        )
    )
