#!/usr/bin/env python3
"""
Prepare MultiQC helper inputs for the refdata-preparation workflow.

Usage:
    prepare_refdata_prep_multiqc_inputs.py [options] <methods_md>
        <diagram_svg> <inventory_input_tsv> <refdata_dir> <download_metadata_dir>
        <validation_dir> <inventory_dir> <report_path> <multiqc_env_yml>

Arguments:
    <methods_md>             Methods paragraph file for the workflow.
    <diagram_svg>            SVG diagram to embed into the report.
    <inventory_input_tsv>    Staged refdata inventory TSV produced by the workflow.
    <refdata_dir>            Repository-relative refdata directory.
    <download_metadata_dir>  Directory containing download metadata JSON files.
    <validation_dir>         Directory containing validation JSON files.
    <inventory_dir>          Directory containing the inventory TSV.
    <report_path>            Repository-relative path of the MultiQC report.
    <multiqc_env_yml>        Conda environment file used for MultiQC rendering.

Options:
    -m --methods-html PATH     Write the HTML methods section to PATH.
    -d --diagram-html PATH     Write the HTML diagram section to PATH.
    -l --locations-tsv PATH    Write the output-locations TSV to PATH.
    -s --software-versions-tsv PATH
                                Write the software and reference versions TSV.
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


def read_svg_markup(diagram_svg: str) -> str:
    svg_text = pathlib.Path(diagram_svg).read_text(encoding="utf-8").strip()
    if svg_text.startswith("<?xml"):
        svg_text = svg_text.split("?>", 1)[1].lstrip()
    return svg_text


def write_pipeline_diagram_html(diagram_svg: str, diagram_html: str) -> None:
    svg_markup = read_svg_markup(diagram_svg)
    html = (
        "<!--\n"
        "id: pipeline_diagram\n"
        'section_name: "Pipeline diagram"\n'
        'description: "Workflow diagram showing reference acquisition and '
        'its immediate context"\n'
        "-->\n"
        '<div style="max-width: 1200px; margin: 0 auto;">\n'
        f"{svg_markup}\n"
        "</div>\n"
    )
    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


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


def parse_conda_versions(
    env_yml: str,
    package_names: list[str],
) -> dict[str, str]:
    versions: dict[str, str] = {}
    wanted = {name.lower(): name for name in package_names}
    for raw_line in pathlib.Path(env_yml).read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line.startswith("- "):
            continue
        dependency = line[2:].strip()
        if not dependency or dependency.startswith("pip:"):
            continue
        if "=" not in dependency:
            continue
        package_name, package_version = dependency.split("=", 1)
        package_key = package_name.strip().lower()
        if package_key in wanted:
            versions[wanted[package_key]] = package_version.strip()
    return versions


def inventory_rows(inventory_tsv: str) -> list[dict[str, str]]:
    with pathlib.Path(inventory_tsv).open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_software_versions_tsv(
    software_versions_tsv: str,
    inventory_tsv: str,
    multiqc_env_yml: str,
) -> None:
    package_versions = parse_conda_versions(
        multiqc_env_yml,
        ["multiqc", "python"],
    )
    rows = [
        [
            "db_ncbi_assembly",
            "database",
            "NCBI Assembly",
            "accession-resolved retrieval",
            "Assembly assets are retrieved from NCBI by accession.",
        ],
        [
            "db_ncbi_nucleotide",
            "database",
            "NCBI Nucleotide",
            "accession-resolved retrieval",
            "Sequence records are retrieved from NCBI by accession.",
        ],
    ]

    for package_name in sorted(package_versions):
        display_name = "MultiQC" if package_name == "multiqc" else "Python"
        description = (
            "Report aggregation and rendering."
            if package_name == "multiqc"
            else "Runtime used inside the MultiQC rendering environment."
        )
        rows.append(
            [
                f"software_{package_name}",
                "software",
                display_name,
                package_versions[package_name],
                description,
            ]
        )

    for row in sorted(inventory_rows(inventory_tsv), key=lambda item: item["organism"]):
        reference_id = row["reference_id"]
        if reference_id == "human_host_reference":
            entry_id = "ref_seq_human"
        elif reference_id == "rat_host_reference":
            entry_id = "ref_seq_rat"
        elif reference_id == "hev_c1_reference":
            entry_id = "ref_seq_hev_c1"
        else:
            entry_id = f"ref_seq_{reference_id}"
        rows.append(
            [
                entry_id,
                "reference_sequence",
                row["organism"],
                row["accession"],
                reference_id,
            ]
        )

    with pathlib.Path(software_versions_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["Entry ID", "Category", "Resource", "Version or accession", "Notes"]
        )
        writer.writerows(rows)


def prepare_refdata_prep_multiqc_inputs(
    methods_md: str,
    diagram_svg: str,
    inventory_input_tsv: str,
    refdata_dir: str,
    download_metadata_dir: str,
    validation_dir: str,
    inventory_dir: str,
    report_path: str,
    multiqc_env_yml: str,
    methods_html: str,
    diagram_html: str,
    locations_tsv: str,
    software_versions_tsv: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    write_locations_tsv(
        locations_tsv=locations_tsv,
        refdata_dir=refdata_dir,
        download_metadata_dir=download_metadata_dir,
        validation_dir=validation_dir,
        inventory_dir=inventory_dir,
        inventory_tsv=f"{inventory_dir}/refdata_inventory.tsv",
        report_path=report_path,
    )
    write_software_versions_tsv(
        software_versions_tsv=software_versions_tsv,
        inventory_tsv=inventory_input_tsv,
        multiqc_env_yml=multiqc_env_yml,
    )
    logger.info(f"Wrote methods HTML to `{methods_html}`.")
    logger.info(f"Wrote pipeline diagram HTML to `{diagram_html}`.")
    logger.info(f"Wrote output locations TSV to `{locations_tsv}`.")
    logger.info(
        f"Wrote software and reference versions TSV to "
        f"`{software_versions_tsv}`."
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    diagram_svg = str(arguments["<diagram_svg>"])
    inventory_input_tsv = str(arguments["<inventory_input_tsv>"])
    refdata_dir = str(arguments["<refdata_dir>"])
    download_metadata_dir = str(arguments["<download_metadata_dir>"])
    validation_dir = str(arguments["<validation_dir>"])
    inventory_dir = str(arguments["<inventory_dir>"])
    report_path = str(arguments["<report_path>"])
    multiqc_env_yml = str(arguments["<multiqc_env_yml>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    locations_tsv = require_option(
        arguments["--locations-tsv"], "--locations-tsv"
    )
    software_versions_tsv = require_option(
        arguments["--software-versions-tsv"],
        "--software-versions-tsv",
    )

    sys.exit(
        prepare_refdata_prep_multiqc_inputs(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            inventory_input_tsv=inventory_input_tsv,
            refdata_dir=refdata_dir,
            download_metadata_dir=download_metadata_dir,
            validation_dir=validation_dir,
            inventory_dir=inventory_dir,
            report_path=report_path,
            multiqc_env_yml=multiqc_env_yml,
            methods_html=methods_html,
            diagram_html=diagram_html,
            locations_tsv=locations_tsv,
            software_versions_tsv=software_versions_tsv,
        )
    )
