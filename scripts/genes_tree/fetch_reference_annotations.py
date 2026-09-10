#!/usr/bin/env python3
"""
Fetch the GenBank records for the tree reference accessions in one request.

The per-gene phylogeny needs each reference's own gene coordinates. Projecting
the HEV-C1 reference proteins onto the references cannot supply them for ORF3:
that gene is short and poorly conserved, so protein homology fails across the
C1/C3/C4 boundary exactly where the outgroups sit. The submitters do annotate
it, so the records themselves are the better source.

The records are cached: an existing, non-empty output is reused unless --force
is given, so a rerun does not hit NCBI again.

Usage:
    fetch_reference_annotations.py [options] <accessions_tsv> <output_genbank>

Arguments:
    <accessions_tsv>   Tree reference metadata TSV with an `accession` column.
    <output_genbank>   Multi-record GenBank file to write.

Options:
    -f --force         Redownload even when the output already exists.
    --batch-size N     Accessions per efetch request [default: 200].
    --timeout SECONDS  HTTP timeout [default: 120].
    -v --verbose       Enable verbose logging.
    -q --quiet         Suppress log output.
    -V --version       Show the script version and exit.
    -h --help          Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys
import urllib.error
import urllib.parse
import urllib.request

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"

EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        return
    logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_accessions(path: pathlib.Path) -> list[str]:
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or "accession" not in rows[0]:
        raise SystemExit(f"No `accession` column in {path}")
    seen, accessions = set(), []
    for row in rows:
        accession = (row.get("accession") or "").strip()
        if accession and accession not in seen:
            seen.add(accession)
            accessions.append(accession)
    return accessions


def efetch(accessions: list[str], timeout: int) -> str:
    query = urllib.parse.urlencode({
        "db": "nucleotide",
        "id": ",".join(accessions),
        "rettype": "gb",
        "retmode": "text",
    })
    request = urllib.request.Request(
        f"{EFETCH_URL}?{query}",
        headers={"User-Agent": "hev-c1-genes-tree/1.0"},
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return response.read().decode("utf-8")
    except urllib.error.URLError as exc:
        raise SystemExit(f"NCBI efetch failed: {exc}") from exc


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    output = pathlib.Path(args["<output_genbank>"])
    if output.exists() and output.stat().st_size > 0 and not args["--force"]:
        cached = output.read_text(encoding="utf-8").count("\nLOCUS       ") + \
            output.read_text(encoding="utf-8").startswith("LOCUS")
        logger.info(f"Reusing cached {output} ({cached} records); pass --force to refetch.")
        return 0

    accessions = read_accessions(pathlib.Path(args["<accessions_tsv>"]))
    logger.info(f"Fetching {len(accessions)} GenBank records from NCBI.")

    batch_size = int(args["--batch-size"])
    timeout = int(args["--timeout"])
    chunks = [accessions[i:i + batch_size] for i in range(0, len(accessions), batch_size)]
    text = "".join(efetch(chunk, timeout) for chunk in chunks)

    retrieved = text.count("LOCUS       ")
    if retrieved != len(accessions):
        # A silently short record set would drop taxa from a gene tree without
        # explanation, so fail here rather than downstream.
        raise SystemExit(
            f"Expected {len(accessions)} records, got {retrieved}. Refusing to write "
            "a partial annotation set."
        )

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(text, encoding="utf-8")
    logger.info(f"Wrote {retrieved} records to {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
