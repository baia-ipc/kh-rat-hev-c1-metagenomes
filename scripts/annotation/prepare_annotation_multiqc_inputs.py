#!/usr/bin/env python3
"""
Prepare MultiQC inputs for the annotation workflow.

Usage:
    prepare_annotation_multiqc_inputs.py [options]
        <methods_md> <diagram_svg> <env_yml> <reference_accession>
        <reference_features_tsv> <feature_presence_tsv> <per_sample_summary_tsv>
        <coordinate_presence_tsv> <gene_order_tsv>

Arguments:
    <methods_md>               Methods paragraph file for the workflow.
    <diagram_svg>              SVG diagram to embed into the report.
    <env_yml>                  Conda environment file used for the workflow.
    <reference_accession>      HEV-C1 reference accession label (e.g. NC_038504.1).
    <reference_features_tsv>   Reference features TSV (from extract_reference_proteins).
    <feature_presence_tsv>     MultiQC-shaped Prokka-CDS feature presence TSV.
    <per_sample_summary_tsv>   MultiQC-shaped per-sample summary TSV.
    <coordinate_presence_tsv>  MultiQC-shaped coordinate-aware presence TSV.
    <gene_order_tsv>           MultiQC-shaped per-sample gene-order/structural TSV.

Options:
    -m --methods-html PATH             Write the HTML methods section to PATH.
    -d --diagram-html PATH             Write the HTML diagram section to PATH.
    -w --software-versions-tsv PATH    Write the versions TSV to PATH.
    --feature-presence-out PATH        Copy of the Prokka presence TSV staged for MultiQC.
    --per-sample-summary-out PATH      Copy of the per-sample summary staged for MultiQC.
    --coordinate-presence-out PATH     Copy of the coordinate presence TSV staged for MultiQC.
    --gene-order-out PATH              Copy of the gene-order TSV staged for MultiQC.
    -v --verbose                       Enable verbose logging.
    -q --quiet                         Suppress log output.
    -V --version                       Show the script version and exit.
    -h --help                          Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import shutil
import sys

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
        'description: "Per-consensus Prokka annotation with HEV-C1 as trusted protein source"\n'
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
        'description: "Workflow diagram showing per-consensus Prokka annotation"\n'
        "-->\n"
        '<div style="max-width: 1200px; margin: 0 auto;">\n'
        f"{svg_markup}\n"
        "</div>\n"
    )
    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


def package_versions(env_yml: str) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    for raw in pathlib.Path(env_yml).read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line.startswith("- "):
            continue
        spec = line[2:].strip()
        if "=" in spec:
            name, _, version = spec.partition("=")
            pairs.append((name.strip(), version.strip()))
        else:
            pairs.append((spec, ""))
    return pairs


def count_reference_features(reference_features_tsv: str) -> int:
    with pathlib.Path(reference_features_tsv).open(
        "r", encoding="utf-8", newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return sum(1 for _ in reader)


def write_software_versions_tsv(
    software_versions_tsv: str,
    env_yml: str,
    reference_accession: str,
    reference_features_tsv: str,
) -> None:
    rows: list[list[str]] = []
    for name, version in package_versions(env_yml):
        rows.append([name, version, "conda package"])
    rows.append(
        [
            "HEV-C1 reference",
            reference_accession,
            "NCBI nucleotide accession (fetched as GenBank)",
        ]
    )
    rows.append(
        [
            "HEV-C1 reference features",
            str(count_reference_features(reference_features_tsv)),
            "Features extracted from the reference GenBank record",
        ]
    )
    with pathlib.Path(software_versions_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Software", "Version", "Notes"])
        writer.writerows(rows)


def copy_through(source: str, destination: str) -> None:
    source_path = pathlib.Path(source)
    destination_path = pathlib.Path(destination)
    if source_path.resolve() == destination_path.resolve():
        return
    shutil.copy2(source_path, destination_path)


def prepare_annotation_multiqc_inputs(
    methods_md: str,
    diagram_svg: str,
    env_yml: str,
    reference_accession: str,
    reference_features_tsv: str,
    feature_presence_tsv: str,
    per_sample_summary_tsv: str,
    coordinate_presence_tsv: str,
    gene_order_tsv: str,
    methods_html: str,
    diagram_html: str,
    software_versions_tsv: str,
    feature_presence_out: str,
    per_sample_summary_out: str,
    coordinate_presence_out: str,
    gene_order_out: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    write_software_versions_tsv(
        software_versions_tsv,
        env_yml,
        reference_accession,
        reference_features_tsv,
    )
    copy_through(feature_presence_tsv, feature_presence_out)
    copy_through(per_sample_summary_tsv, per_sample_summary_out)
    copy_through(coordinate_presence_tsv, coordinate_presence_out)
    copy_through(gene_order_tsv, gene_order_out)
    logger.info("Annotation MultiQC inputs staged.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sys.exit(
        prepare_annotation_multiqc_inputs(
            methods_md=str(arguments["<methods_md>"]),
            diagram_svg=str(arguments["<diagram_svg>"]),
            env_yml=str(arguments["<env_yml>"]),
            reference_accession=str(arguments["<reference_accession>"]),
            reference_features_tsv=str(arguments["<reference_features_tsv>"]),
            feature_presence_tsv=str(arguments["<feature_presence_tsv>"]),
            per_sample_summary_tsv=str(arguments["<per_sample_summary_tsv>"]),
            coordinate_presence_tsv=str(arguments["<coordinate_presence_tsv>"]),
            gene_order_tsv=str(arguments["<gene_order_tsv>"]),
            methods_html=require_option(
                arguments["--methods-html"], "--methods-html"
            ),
            diagram_html=require_option(
                arguments["--diagram-html"], "--diagram-html"
            ),
            software_versions_tsv=require_option(
                arguments["--software-versions-tsv"], "--software-versions-tsv"
            ),
            feature_presence_out=require_option(
                arguments["--feature-presence-out"], "--feature-presence-out"
            ),
            per_sample_summary_out=require_option(
                arguments["--per-sample-summary-out"], "--per-sample-summary-out"
            ),
            coordinate_presence_out=require_option(
                arguments["--coordinate-presence-out"], "--coordinate-presence-out"
            ),
            gene_order_out=require_option(
                arguments["--gene-order-out"], "--gene-order-out"
            ),
        )
    )
