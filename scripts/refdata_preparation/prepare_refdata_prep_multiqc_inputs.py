#!/usr/bin/env python3
"""
Prepare MultiQC helper inputs for the refdata-preparation workflow.

Usage:
    prepare_refdata_prep_multiqc_inputs.py [options] <methods_md>
        <inventory_tsv> <refdata_dir> <download_metadata_dir>
        <validation_dir> <inventory_dir> <report_path>

Arguments:
    <methods_md>             Methods paragraph file for the workflow.
    <inventory_tsv>          Refdata inventory TSV produced by the workflow.
    <refdata_dir>            Repository-relative refdata directory.
    <download_metadata_dir>  Directory containing download metadata JSON files.
    <validation_dir>         Directory containing validation JSON files.
    <inventory_dir>          Directory containing the inventory TSV.
    <report_path>            Repository-relative path of the MultiQC report.

Options:
    -m --methods-html PATH     Write the HTML methods section to PATH.
    -l --locations-tsv PATH    Write the output-locations TSV to PATH.
    -v --verbose               Enable verbose logging.
    -q --quiet                 Suppress log output.
    -V --version               Show the script version and exit.
    -h --help                  Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys
from typing import Iterable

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


def write_methods_html(methods_md: str, methods_html: str) -> None:
    methods_text = pathlib.Path(methods_md).read_text(encoding="utf-8").strip()
    html = (
        "<!--\n"
        "id: methods_summary\n"
        'section_name: "Methods summary"\n'
        'description: "Compact computational summary of reference-data '
        'preparation"\n'
        "-->\n"
        f"{methods_text}\n"
    )
    pathlib.Path(methods_html).write_text(html, encoding="utf-8")


def location_rows(
    refdata_dir: str,
    download_metadata_dir: str,
    validation_dir: str,
    inventory_dir: str,
    inventory_tsv: str,
    report_path: str,
) -> Iterable[list[str]]:
    return [
        [
            "refdata_root",
            refdata_dir,
            "Unchanged reference assets downloaded for pipeline execution",
        ],
        [
            "download_metadata",
            download_metadata_dir,
            "Per-reference download metadata JSON files",
        ],
        [
            "validation_records",
            validation_dir,
            "Per-reference validation JSON files",
        ],
        [
            "inventory_directory",
            inventory_dir,
            "Directory containing the machine-readable refdata inventory",
        ],
        [
            "inventory_tsv",
            inventory_tsv,
            "Validated reference inventory table",
        ],
        [
            "multiqc_report",
            report_path,
            "Rendered MultiQC report for the refdata-preparation workflow",
        ],
    ]


def write_locations_tsv(
    locations_tsv: str,
    refdata_dir: str,
    download_metadata_dir: str,
    validation_dir: str,
    inventory_dir: str,
    inventory_tsv: str,
    report_path: str,
) -> None:
    with pathlib.Path(locations_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Artifact", "Relative path", "Description"])
        for row in location_rows(
            refdata_dir=refdata_dir,
            download_metadata_dir=download_metadata_dir,
            validation_dir=validation_dir,
            inventory_dir=inventory_dir,
            inventory_tsv=inventory_tsv,
            report_path=report_path,
        ):
            writer.writerow(row)


def prepare_refdata_prep_multiqc_inputs(
    methods_md: str,
    inventory_tsv: str,
    refdata_dir: str,
    download_metadata_dir: str,
    validation_dir: str,
    inventory_dir: str,
    report_path: str,
    methods_html: str,
    locations_tsv: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_locations_tsv(
        locations_tsv=locations_tsv,
        refdata_dir=refdata_dir,
        download_metadata_dir=download_metadata_dir,
        validation_dir=validation_dir,
        inventory_dir=inventory_dir,
        inventory_tsv=inventory_tsv,
        report_path=report_path,
    )
    logger.info(f"Wrote methods HTML to `{methods_html}`.")
    logger.info(f"Wrote output locations TSV to `{locations_tsv}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    inventory_tsv = str(arguments["<inventory_tsv>"])
    refdata_dir = str(arguments["<refdata_dir>"])
    download_metadata_dir = str(arguments["<download_metadata_dir>"])
    validation_dir = str(arguments["<validation_dir>"])
    inventory_dir = str(arguments["<inventory_dir>"])
    report_path = str(arguments["<report_path>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    locations_tsv = require_option(
        arguments["--locations-tsv"], "--locations-tsv"
    )

    sys.exit(
        prepare_refdata_prep_multiqc_inputs(
            methods_md=methods_md,
            inventory_tsv=inventory_tsv,
            refdata_dir=refdata_dir,
            download_metadata_dir=download_metadata_dir,
            validation_dir=validation_dir,
            inventory_dir=inventory_dir,
            report_path=report_path,
            methods_html=methods_html,
            locations_tsv=locations_tsv,
        )
    )
