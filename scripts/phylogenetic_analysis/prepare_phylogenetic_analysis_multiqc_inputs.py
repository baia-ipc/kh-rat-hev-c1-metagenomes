#!/usr/bin/env python3
"""
Prepare comprehensive MultiQC inputs for phylogenetic analysis workflow.

Usage:
    prepare_phylogenetic_analysis_multiqc_inputs.py [options]
        <methods_md> <diagram_svg> <report_path> <env_yml>
        <filtering_tsv> <alignment_fasta> <trimmed_fasta> <tree_iqtree>

Arguments:
    <methods_md>         Methods paragraph file for the workflow.
    <diagram_svg>        SVG diagram to embed into the report.
    <report_path>        Run-relative path of the MultiQC report.
    <env_yml>            Conda environment file used for the workflow.
    <filtering_tsv>      Consensus filtering results TSV.
    <alignment_fasta>    MAFFT alignment FASTA file.
    <trimmed_fasta>      trimAl trimmed FASTA file.
    <tree_iqtree>        IQ-TREE model selection output file.

Options:
    -m --methods-html PATH             Write the HTML methods section to PATH.
    -d --diagram-html PATH             Write the HTML diagram section to PATH.
    -l --locations-tsv PATH            Write the output-locations TSV to PATH.
    -w --software-versions-tsv PATH    Write the versions TSV to PATH.
    --filtering-table PATH             Write filtering summary table to PATH.
    --alignment-table PATH             Write alignment statistics table to PATH.
    --trimming-table PATH              Write trimming statistics table to PATH.
    --tree-table PATH                  Write tree inference statistics table to PATH.
    -v --verbose                       Enable verbose logging.
    -q --quiet                         Suppress log output.
    -V --version                       Show the script version and exit.
    -h --help                          Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import re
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


def write_locations_tsv(locations_tsv: str, report_path: str) -> None:
    rows = [
        ["filtered_consensus", "outs/6_phylogenetic_analysis/1_filtering/filtered_consensus.fasta", "Quality-filtered consensus sequences"],
        ["consensus_selection", "outs/6_phylogenetic_analysis/1_filtering/consensus_selection.tsv", "Consensus filtering results with metrics"],
        ["alignment", "outs/6_phylogenetic_analysis/2_alignment/mafft_aligned.fasta", "Multiple sequence alignment (MAFFT)"],
        ["trimmed_alignment", "outs/6_phylogenetic_analysis/3_trimming/trimmed_aligned.fasta", "Trimmed alignment (trimAl)"],
        ["tree_newick", "outs/6_phylogenetic_analysis/4_tree_inference/tree.treefile", "Phylogenetic tree in Newick format"],
        ["tree_nexus", "outs/6_phylogenetic_analysis/4_tree_inference/tree.splits.nex", "Phylogenetic tree in Nexus format with bootstrap support"],
        ["tree_contree", "outs/6_phylogenetic_analysis/4_tree_inference/tree.contree", "Consensus tree"],
        ["tree_iqtree", "outs/6_phylogenetic_analysis/4_tree_inference/tree.iqtree", "Full IQ-TREE model selection report"],
        ["tree_log", "outs/6_phylogenetic_analysis/4_tree_inference/tree.log", "IQ-TREE run log"],
        ["tree_statistics", "outs/6_phylogenetic_analysis/4_tree_inference/tree_statistics.tsv", "Tree model selection and statistics"],
        ["multiqc_report", report_path, "Rendered MultiQC report for phylogenetic analysis"],
    ]
    with pathlib.Path(locations_tsv).open("w", encoding="utf-8", newline="") as handle:
        handle.write("Artifact\tRelative path\tDescription\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def write_software_versions_tsv(software_versions_tsv: str, env_yml: str) -> None:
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


def count_fasta_stats(fasta_path: pathlib.Path) -> tuple[int, int]:
    """Count sequences and total bases in FASTA file."""
    count = 0
    total_length = 0
    if not fasta_path.exists():
        return 0, 0
    with fasta_path.open("r") as f:
        current_length = 0
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_length > 0:
                    total_length += current_length
                current_length = 0
                count += 1
            else:
                current_length += len(line)
        if current_length > 0:
            total_length += current_length
    return count, total_length


def write_filtering_table(filtering_tsv: str, output_path: str) -> None:
    """Generate filtering stage summary."""
    rows: list[list[str]] = [["Metric", "Value"], ["Tool", "filter_consensus_sequences.py"]]

    passed = 0
    failed = 0
    filter_data = []

    if pathlib.Path(filtering_tsv).exists():
        with open(filtering_tsv) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                filter_data.append(row)
                if row.get("Pass Filter", "").lower() == "yes":
                    passed += 1
                else:
                    failed += 1

    rows.append(["Total Samples", str(len(filter_data))])
    rows.append(["Passed Filters", str(passed)])
    rows.append(["Failed Filters", str(failed)])
    rows.append(["Filter Thresholds", "depth >50x, N <5%, coverage >90%"])

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def write_alignment_table(alignment_fasta: str, output_path: str) -> None:
    """Generate alignment stage summary."""
    align_path = pathlib.Path(alignment_fasta)
    seq_count, total_length = count_fasta_stats(align_path)

    if seq_count > 0:
        alignment_length = total_length // seq_count
    else:
        alignment_length = 0

    rows = [
        ["Metric", "Value"],
        ["Tool", "MAFFT v7.4+"],
        ["Algorithm", "L-INS-i (local pair alignment + iterative refinement)"],
        ["Number of Sequences Aligned", str(seq_count)],
        ["Alignment Length (bp)", str(alignment_length)],
        ["Total Nucleotides", str(total_length)],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def write_trimming_table(alignment_fasta: str, trimmed_fasta: str, output_path: str) -> None:
    """Generate trimming stage summary."""
    align_path = pathlib.Path(alignment_fasta)
    trimmed_path = pathlib.Path(trimmed_fasta)

    _, align_length = count_fasta_stats(align_path)
    _, trimmed_length = count_fasta_stats(trimmed_path)

    if align_length > 0:
        retained_pct = (trimmed_length / align_length) * 100
        removed = align_length - trimmed_length
    else:
        retained_pct = 0
        removed = 0

    rows = [
        ["Metric", "Value"],
        ["Tool", "trimAl v1.4+"],
        ["Mode", "automated1 (automated parameter selection)"],
        ["Alignment Sites Before", str(align_length)],
        ["Alignment Sites After", str(trimmed_length)],
        ["Sites Removed", str(removed)],
        ["Percent Sites Retained", f"{retained_pct:.2f}%"],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def extract_iqtree_stats(iqtree_path: str) -> dict[str, str]:
    """Extract key statistics from IQ-TREE output file."""
    stats = {}
    if not pathlib.Path(iqtree_path).exists():
        return stats

    with open(iqtree_path) as f:
        content = f.read()

    model_match = re.search(r"Best-fit model according to BIC: (\S+)", content)
    if model_match:
        stats["best_model"] = model_match.group(1)

    seq_match = re.search(r"Input data: (\d+) sequences", content)
    if seq_match:
        stats["num_sequences"] = seq_match.group(1)

    sites_match = re.search(r"with (\d+) nucleotide sites", content)
    if sites_match:
        stats["num_sites"] = sites_match.group(1)

    const_match = re.search(r"Number of constant sites: \d+ \(= ([\d.]+)%", content)
    if const_match:
        stats["constant_sites_pct"] = const_match.group(1)

    pars_match = re.search(r"Number of parsimony informative sites: (\d+)", content)
    if pars_match:
        stats["parsimony_sites"] = pars_match.group(1)

    ll_match = re.search(r"Log-likelihood of the tree: ([-\d.]+)", content)
    if ll_match:
        stats["log_likelihood"] = ll_match.group(1)

    bic_match = re.search(r"Bayesian information criterion \(BIC\): ([-\d.]+)", content)
    if bic_match:
        stats["bic"] = bic_match.group(1)

    aic_match = re.search(r"Akaike information criterion \(AIC\): ([-\d.]+)", content)
    if aic_match:
        stats["aic"] = aic_match.group(1)

    return stats


def write_tree_table(iqtree_path: str, output_path: str) -> None:
    """Generate tree inference stage summary."""
    stats = extract_iqtree_stats(iqtree_path)

    rows = [
        ["Metric", "Value"],
        ["Tool", "IQ-TREE v2.2+"],
        ["Model Selection", "MFP (ModelFinder Plus)"],
        ["Best-fit Model (BIC)", stats.get("best_model", "N/A")],
        ["Number of Sequences", stats.get("num_sequences", "N/A")],
        ["Alignment Length (bp)", stats.get("num_sites", "N/A")],
        ["Constant Sites (%)", stats.get("constant_sites_pct", "N/A")],
        ["Parsimony Informative Sites", stats.get("parsimony_sites", "N/A")],
        ["Log-likelihood", stats.get("log_likelihood", "N/A")],
        ["AIC Score", stats.get("aic", "N/A")],
        ["BIC Score", stats.get("bic", "N/A")],
        ["Bootstrap", "1000 ultrafast bootstrap (UFBoot2)"],
        ["Alternative Topology Test", "1000 SH-aLRT replicates"],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def main(
    methods_md: str,
    diagram_svg: str,
    report_path: str,
    env_yml: str,
    filtering_tsv: str,
    alignment_fasta: str,
    trimmed_fasta: str,
    tree_iqtree: str,
    methods_html: str,
    diagram_html: str,
    locations_tsv: str,
    software_versions_tsv: str,
    filtering_table: str,
    alignment_table: str,
    trimming_table: str,
    tree_table: str,
) -> int:
    """Generate all MultiQC input files."""
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    write_locations_tsv(locations_tsv, report_path)
    write_software_versions_tsv(software_versions_tsv, env_yml)
    write_filtering_table(filtering_tsv, filtering_table)
    write_alignment_table(alignment_fasta, alignment_table)
    write_trimming_table(alignment_fasta, trimmed_fasta, trimming_table)
    write_tree_table(tree_iqtree, tree_table)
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
    filtering_tsv = str(arguments["<filtering_tsv>"])
    alignment_fasta = str(arguments["<alignment_fasta>"])
    trimmed_fasta = str(arguments["<trimmed_fasta>"])
    tree_iqtree = str(arguments["<tree_iqtree>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    locations_tsv = require_option(arguments["--locations-tsv"], "--locations-tsv")
    software_versions_tsv = require_option(arguments["--software-versions-tsv"], "--software-versions-tsv")
    filtering_table = require_option(arguments["--filtering-table"], "--filtering-table")
    alignment_table = require_option(arguments["--alignment-table"], "--alignment-table")
    trimming_table = require_option(arguments["--trimming-table"], "--trimming-table")
    tree_table = require_option(arguments["--tree-table"], "--tree-table")

    sys.exit(
        main(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            report_path=report_path,
            env_yml=env_yml,
            filtering_tsv=filtering_tsv,
            alignment_fasta=alignment_fasta,
            trimmed_fasta=trimmed_fasta,
            tree_iqtree=tree_iqtree,
            methods_html=methods_html,
            diagram_html=diagram_html,
            locations_tsv=locations_tsv,
            software_versions_tsv=software_versions_tsv,
            filtering_table=filtering_table,
            alignment_table=alignment_table,
            trimming_table=trimming_table,
            tree_table=tree_table,
        )
    )
