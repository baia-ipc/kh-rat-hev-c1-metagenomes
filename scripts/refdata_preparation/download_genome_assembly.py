#!/usr/bin/env python3
"""
Download one genome assembly reference and emit download metadata.

Usage:
    download_genome_assembly.py [options] <reference_id> <organism>
        <accession> <accession_kind> <intended_use> <output_root>
        <relative_root>

Arguments:
    <reference_id>    Manifest reference identifier.
    <organism>        Reference organism name.
    <accession>       NCBI assembly accession to resolve and download.
    <accession_kind>  Reference kind, expected to be `genome_assembly`.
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

import gzip
import hashlib
import json
import pathlib
import shutil
import sys
import urllib.error
import urllib.parse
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


def fetch_json(url: str) -> dict[str, Any]:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "hev-c1-refdata-prep/1.0"},
    )
    with urllib.request.urlopen(request) as response:
        return json.load(response)


def download_file(url: str, target_path: pathlib.Path) -> None:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "hev-c1-refdata-prep/1.0"},
    )
    with urllib.request.urlopen(request) as response:
        with target_path.open("wb") as handle:
            shutil.copyfileobj(response, handle)


def validate_gzip_file(path: pathlib.Path) -> None:
    try:
        with gzip.open(path, "rb") as handle:
            for _ in iter(lambda: handle.read(1024 * 1024), b""):
                pass
    except OSError as exc:
        raise SystemExit(
            f"Genome assembly archive `{path}` is not a valid gzip file: {exc}"
        ) from exc


def lookup_assembly_download_url(accession: str) -> str:
    query = urllib.parse.quote(f"{accession}[Assembly Accession]")
    esearch_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=assembly&retmode=json&term={query}"
    )
    esearch_payload = fetch_json(esearch_url)
    id_list = esearch_payload.get("esearchresult", {}).get("idlist", [])
    if len(id_list) != 1:
        raise SystemExit(
            f"Expected exactly one assembly record for `{accession}`, found "
            f"{len(id_list)}."
        )

    uid = str(id_list[0])
    esummary_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        f"?db=assembly&id={uid}&retmode=json"
    )
    esummary_payload = fetch_json(esummary_url)
    result = esummary_payload.get("result", {})
    doc = result.get(uid, {})

    ftp_path = doc.get("ftppath_refseq") or doc.get("ftppath_genbank")
    if not ftp_path:
        raise SystemExit(
            f"No RefSeq or GenBank FTP path was returned for assembly "
            f"`{accession}`."
        )

    http_base = str(ftp_path).replace("ftp://", "https://")
    basename = pathlib.PurePosixPath(http_base).name
    return f"{http_base}/{basename}_genomic.fna.gz"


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


def download_genome_assembly(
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

    try:
        source_url = lookup_assembly_download_url(accession)
    except urllib.error.URLError as exc:
        raise SystemExit(
            f"Failed to resolve assembly accession `{accession}`: {exc}"
        ) from exc

    target_name = pathlib.PurePosixPath(source_url).name
    target_file = target_dir / target_name
    tmp_file = target_file.with_suffix(f"{target_file.suffix}.tmp")

    downloaded = False
    reuse_existing = target_file.exists() and target_file.stat().st_size > 0 and not force

    if reuse_existing:
        logger.info(
            f"Validating existing genome assembly for `{accession}` at "
            f"`{target_file}`."
        )
        try:
            validate_gzip_file(target_file)
        except SystemExit:
            logger.warning(
                f"Existing genome assembly for `{accession}` is invalid. "
                "Redownloading the archive."
            )
            target_file.unlink(missing_ok=True)
            reuse_existing = False

    if force or not reuse_existing:
        logger.info(f"Downloading genome assembly `{accession}`.")
        try:
            download_file(source_url, tmp_file)
        except urllib.error.URLError as exc:
            raise SystemExit(
                f"Failed to download genome assembly `{accession}` from "
                f"`{source_url}`: {exc}"
            ) from exc
        validate_gzip_file(tmp_file)
        tmp_file.replace(target_file)
        downloaded = True
    else:
        logger.info(
            f"Reusing existing genome assembly for `{accession}` at "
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
        download_genome_assembly(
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
