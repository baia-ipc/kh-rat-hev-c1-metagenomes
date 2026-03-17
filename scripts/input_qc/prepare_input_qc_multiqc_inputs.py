#!/usr/bin/env python3
"""
Prepare MultiQC helper inputs for the input-QC workflow.

Usage:
    prepare_input_qc_multiqc_inputs.py [options] <methods_md> <report_path>
        <fastqc_dir> <trimmed_dir> <metrics_dir> <fastp_json>...

Arguments:
    <methods_md>   Methods paragraph file for the workflow.
    <report_path>  Repository-relative path of the MultiQC report.
    <fastqc_dir>   Repository-relative FastQC output directory.
    <trimmed_dir>  Repository-relative trimmed-read output directory.
    <metrics_dir>  Repository-relative metrics directory.
    <fastp_json>   fastp JSON report to include in the summary.

Options:
    -m --methods-html PATH            Write the HTML methods section to PATH.
    -l --locations-tsv PATH           Write the output-locations TSV to PATH.
    -s --filtering-summary-tsv PATH   Write the filtering summary TSV to PATH.
    -v --verbose                      Enable verbose logging.
    -q --quiet                        Suppress log output.
    -V --version                      Show the script version and exit.
    -h --help                         Show this help message and exit.
"""

from __future__ import annotations

import csv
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


def sample_id_from_fastp_path(path_str: str) -> str:
    path = pathlib.Path(path_str)
    return path.name.replace(".fastp.json", "")


def write_methods_html(methods_md: str, methods_html: str) -> None:
    methods_text = pathlib.Path(methods_md).read_text(encoding="utf-8").strip()
    html = (
        "<!--\n"
        "id: methods_summary\n"
        'section_name: "Methods summary"\n'
        'description: "Compact computational summary of input QC and '
        'preprocessing"\n'
        "-->\n"
        f"{methods_text}\n"
    )
    pathlib.Path(methods_html).write_text(html, encoding="utf-8")


def write_locations_tsv(
    locations_tsv: str,
    report_path: str,
    fastqc_dir: str,
    trimmed_dir: str,
    metrics_dir: str,
) -> None:
    rows = [
        [
            "fastqc_outputs",
            fastqc_dir,
            "Raw and filtered FastQC HTML and ZIP outputs",
        ],
        [
            "trimmed_reads",
            trimmed_dir,
            "Filtered paired-end FASTQ files",
        ],
        [
            "metrics",
            metrics_dir,
            "Validated manifest, fastp reports, and helper QC tables",
        ],
        [
            "multiqc_report",
            report_path,
            "Rendered MultiQC report for the input-QC workflow",
        ],
    ]

    with pathlib.Path(locations_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Artifact", "Relative path", "Description"])
        writer.writerows(rows)


def filtering_summary_row(fastp_json: str) -> list[Any]:
    sample_id = sample_id_from_fastp_path(fastp_json)
    payload = json.loads(pathlib.Path(fastp_json).read_text(encoding="utf-8"))

    before = payload["summary"]["before_filtering"]
    after = payload["summary"]["after_filtering"]
    filtering = payload.get("filtering_result", {})

    reads_before = int(before["total_reads"])
    reads_after = int(after["total_reads"])
    bases_before = int(before["total_bases"])
    bases_after = int(after["total_bases"])

    retained_reads_pct = 100.0 * reads_after / reads_before if reads_before else 0.0
    retained_bases_pct = 100.0 * bases_after / bases_before if bases_before else 0.0

    return [
        sample_id,
        reads_before,
        reads_after,
        f"{retained_reads_pct:.2f}",
        bases_before,
        bases_after,
        f"{retained_bases_pct:.2f}",
        filtering.get("low_quality_reads", 0),
        filtering.get("too_short_reads", 0),
        filtering.get("too_many_N_reads", 0),
    ]


def write_filtering_summary_tsv(
    filtering_summary_tsv: str,
    fastp_jsons: list[str],
) -> None:
    rows = [filtering_summary_row(path_str) for path_str in sorted(fastp_jsons)]
    with pathlib.Path(filtering_summary_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Reads before filtering",
                "Reads after filtering",
                "Reads retained (%)",
                "Bases before filtering",
                "Bases after filtering",
                "Bases retained (%)",
                "Low-quality reads",
                "Too-short reads",
                "Too-many-N reads",
            ]
        )
        writer.writerows(rows)


def prepare_input_qc_multiqc_inputs(
    methods_md: str,
    report_path: str,
    fastqc_dir: str,
    trimmed_dir: str,
    metrics_dir: str,
    fastp_jsons: list[str],
    methods_html: str,
    locations_tsv: str,
    filtering_summary_tsv: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_locations_tsv(
        locations_tsv=locations_tsv,
        report_path=report_path,
        fastqc_dir=fastqc_dir,
        trimmed_dir=trimmed_dir,
        metrics_dir=metrics_dir,
    )
    write_filtering_summary_tsv(filtering_summary_tsv, fastp_jsons)
    logger.info(f"Wrote methods HTML to `{methods_html}`.")
    logger.info(f"Wrote output locations TSV to `{locations_tsv}`.")
    logger.info(
        f"Wrote filtering summary TSV to `{filtering_summary_tsv}`."
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    report_path = str(arguments["<report_path>"])
    fastqc_dir = str(arguments["<fastqc_dir>"])
    trimmed_dir = str(arguments["<trimmed_dir>"])
    metrics_dir = str(arguments["<metrics_dir>"])
    fastp_jsons = [str(path) for path in arguments["<fastp_json>"]]
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    locations_tsv = require_option(arguments["--locations-tsv"], "--locations-tsv")
    filtering_summary_tsv = require_option(
        arguments["--filtering-summary-tsv"],
        "--filtering-summary-tsv",
    )

    sys.exit(
        prepare_input_qc_multiqc_inputs(
            methods_md=methods_md,
            report_path=report_path,
            fastqc_dir=fastqc_dir,
            trimmed_dir=trimmed_dir,
            metrics_dir=metrics_dir,
            fastp_jsons=fastp_jsons,
            methods_html=methods_html,
            locations_tsv=locations_tsv,
            filtering_summary_tsv=filtering_summary_tsv,
        )
    )
