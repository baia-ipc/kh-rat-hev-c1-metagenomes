#!/usr/bin/env python3
"""
Prepare MultiQC inputs for phylogenetic analysis workflow.

Usage:
    prepare_phylogenetic_analysis_multiqc_inputs.py [options]
        <methods_md> <diagram_svg> <report_path> <env_yml>

Arguments:
    <methods_md>         Methods paragraph file for the workflow.
    <diagram_svg>        SVG diagram to embed into the report.
    <report_path>        Run-relative path of the MultiQC report.
    <env_yml>            Conda environment file used for the workflow.

Options:
    -m --methods-html PATH             Write the HTML methods section to PATH.
    -d --diagram-html PATH             Write the HTML diagram section to PATH.
    -l --locations-tsv PATH            Write the output-locations TSV to PATH.
    -w --software-versions-tsv PATH    Write the versions TSV to PATH.
    -v --verbose                       Enable verbose logging.
    -q --quiet                         Suppress log output.
    -V --version                       Show the script version and exit.
    -h --help                          Show this help message and exit.
"""

from __future__ import annotations

import pathlib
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


def read_svg_markup(diagram_svg: str) -> str:
    svg_text = pathlib.Path(diagram_svg).read_text(encoding="utf-8").strip()
    if svg_text.startswith("<?xml"):
        svg_text = svg_text.split("?>", 1)[1].lstrip()
    return svg_text


def write_methods_html(methods_md: str, methods_html: str) -> None:
    methods_text = pathlib.Path(methods_md).read_text(encoding="utf-8").strip()
    html = "\n".join(
        [
            "<!--",
            "id: methods_summary",
            'section_name: "Methods summary"',
            (
                'description: "Phylogenetic analysis methods: consensus filtering, '
                'multiple sequence alignment, alignment trimming, and tree inference"'
            ),
            "-->",
            methods_text,
            "",
        ]
    )
    pathlib.Path(methods_html).write_text(html, encoding="utf-8")


def write_pipeline_diagram_html(diagram_svg: str, diagram_html: str) -> None:
    svg_markup = read_svg_markup(diagram_svg)
    html = "\n".join(
        [
            "<!--",
            "id: pipeline_diagram",
            'section_name: "Pipeline diagram"',
            (
                'description: "Workflow diagram showing phylogenetic analysis stages: '
                'filtering, alignment, trimming, and tree inference"'
            ),
            "-->",
            '<div style="max-width: 1200px; margin: 0 auto;">',
            svg_markup,
            "</div>",
            "",
        ]
    )
    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


def write_locations_tsv(
    locations_tsv: str,
    report_path: str,
) -> None:
    rows = [
        ["filtered_consensus", "outs/6_phylogenetic_analysis/1_filtering/filtered_consensus.fasta", "Quality-filtered consensus sequences"],
        ["alignment", "outs/6_phylogenetic_analysis/2_alignment/mafft_aligned.fasta", "Multiple sequence alignment (MAFFT)"],
        ["trimmed_alignment", "outs/6_phylogenetic_analysis/3_trimming/trimmed_aligned.fasta", "Trimmed alignment (trimAl)"],
        ["tree_newick", "outs/6_phylogenetic_analysis/4_tree_inference/tree.treefile", "Phylogenetic tree in Newick format"],
        ["tree_nexus", "outs/6_phylogenetic_analysis/4_tree_inference/tree.splits.nex", "Phylogenetic tree in Nexus format with bootstrap support"],
        ["tree_contree", "outs/6_phylogenetic_analysis/4_tree_inference/tree.contree", "Consensus tree"],
        ["tree_statistics", "outs/6_phylogenetic_analysis/4_tree_inference/tree_statistics.tsv", "Tree model selection and statistics"],
        ["multiqc_report", report_path, "Rendered MultiQC report for phylogenetic analysis"],
    ]
    with pathlib.Path(locations_tsv).open("w", encoding="utf-8", newline="") as handle:
        handle.write("Artifact\tRelative path\tDescription\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def write_software_versions_tsv(
    software_versions_tsv: str,
    env_yml: str,
) -> None:
    versions: dict[str, str] = {}
    for raw_line in pathlib.Path(env_yml).read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line.startswith("- "):
            continue
        dependency = line[2:].strip()
        if not dependency or dependency.startswith("pip:") or "=" not in dependency:
            continue
        package_name, package_version = dependency.split("=", 1)
        key = package_name.strip().lower()
        if key in {"mafft", "trimal", "iqtree", "python"}:
            versions[key] = package_version.strip()

    rows: list[list[str]] = []
    for package_name in sorted(versions):
        rows.append(
            [
                f"software_{package_name}",
                "software",
                package_name,
                versions[package_name],
                "phylogenetic_analysis environment dependency",
            ]
        )

    with pathlib.Path(software_versions_tsv).open("w", encoding="utf-8", newline="") as handle:
        handle.write("Entry ID\tCategory\tResource\tVersion\tNotes\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def prepare_multiqc_inputs(
    methods_md: str,
    diagram_svg: str,
    report_path: str,
    env_yml: str,
    methods_html: str,
    diagram_html: str,
    locations_tsv: str,
    software_versions_tsv: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    write_locations_tsv(locations_tsv, report_path)
    write_software_versions_tsv(software_versions_tsv, env_yml)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    diagram_svg = str(arguments["<diagram_svg>"])
    report_path = str(arguments["<report_path>"])
    env_yml = str(arguments["<env_yml>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    locations_tsv = require_option(arguments["--locations-tsv"], "--locations-tsv")
    software_versions_tsv = require_option(arguments["--software-versions-tsv"], "--software-versions-tsv")

    sys.exit(
        prepare_multiqc_inputs(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            report_path=report_path,
            env_yml=env_yml,
            methods_html=methods_html,
            diagram_html=diagram_html,
            locations_tsv=locations_tsv,
            software_versions_tsv=software_versions_tsv,
        )
    )
