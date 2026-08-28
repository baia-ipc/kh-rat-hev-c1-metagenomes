#!/usr/bin/env python3
"""
Prepare MultiQC helper inputs for the assembly-first contig-selection workflow.

Usage:
    prepare_assembly_and_contigs_taxonomy_selection_multiqc_inputs.py [options]
        <methods_md> <diagram_svg> <reference_manifest> <report_path>
        <assembly_dir> <contig_id_dir> <draft_dir> <coverage_dir> <metrics_dir>
        <env_yml> <classifier> <classifier_db>

Arguments:
    <methods_md>         Methods paragraph file for the workflow.
    <diagram_svg>        SVG diagram to embed into the report.
    <reference_manifest> Active reference manifest for provenance.
    <report_path>        Run-relative path of the MultiQC report.
    <assembly_dir>       Run-relative assembly output directory.
    <contig_id_dir>      Run-relative contig-identification directory.
    <draft_dir>          Run-relative draft-reference directory.
    <coverage_dir>       Run-relative coverage output directory.
    <metrics_dir>        Run-relative metrics directory.
    <env_yml>            Conda environment file used for the workflow.
    <classifier>         Selected classifier backend.
    <classifier_db>      Selected classifier database path or prefix.

Options:
    -m --methods-html PATH             Write the HTML methods section to PATH.
    -d --diagram-html PATH             Write the HTML diagram section to PATH.
    -c --coverage-plots-html PATH      Write the coverage plots HTML gallery to PATH.
    -l --locations-tsv PATH            Write the output-locations TSV to PATH.
    -x --taxonomy-summary-tsv PATH     Write the contig-taxonomy summary TSV to PATH.
    --megahit-taxonomy-summary-tsv PATH
                                       Write the megahit contig-taxonomy summary TSV to PATH.
    --metaspades-taxonomy-summary-tsv PATH
                                       Write the metaspades contig-taxonomy summary TSV to PATH.
    -t --contig-summary-tsv PATH       Write the contig-selection summary TSV to PATH.
    --megahit-contig-summary-tsv PATH  Write the megahit contig-selection summary TSV to PATH.
    --metaspades-contig-summary-tsv PATH
                                       Write the metaSPAdes contig-selection summary TSV to PATH.
    -a --assembly-comparison-tsv PATH  Write the assembler comparison TSV to PATH.
    --megahit-assembly-comparison-tsv PATH
                                        Write the megahit assembler comparison TSV to PATH.
    --metaspades-assembly-comparison-tsv PATH
                                        Write the metaspades assembler comparison TSV to PATH.
    -c --coverage-summary-tsv PATH     Write the coverage summary TSV to PATH.
    --megahit-coverage-summary-tsv PATH
                                        Write the megahit coverage summary TSV to PATH.
    --metaspades-coverage-summary-tsv PATH
                                        Write the metaspades coverage summary TSV to PATH.
    --host-depleted-read-mapping-coverage-tsv PATH
                                        Write the host-depleted read mapping coverage summary TSV to PATH.
    -s --selection-summary-tsv PATH    Write the selected-candidate TSV to PATH.
    --megahit-results-tsv PATH         Write the megahit final-results TSV to PATH.
    --metaspades-results-tsv PATH      Write the metaspades final-results TSV to PATH.
    -w --software-versions-tsv PATH    Write the versions TSV to PATH.
    -v --verbose                       Enable verbose logging.
    -q --quiet                         Suppress log output.
    -V --version                       Show the script version and exit.
    -h --help                          Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys

from docopt import docopt
from loguru import logger


VERSION = "0.2.0"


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
                'description: "Compact computational summary of assembly-first '
                'HEV recovery with contig-level taxonomy selection"'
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
                'description: "Workflow diagram showing full-read assembly, '
                'contig-level HEV selection, and consensus recovery"'
            ),
            "-->",
            '<div style="max-width: 1200px; margin: 0 auto;">',
            svg_markup,
            "</div>",
            "",
        ]
    )
    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


def write_coverage_plots_html(coverage_plots_html: str) -> None:
    svg_files = sorted(pathlib.Path(".").glob("*.coverage.svg"))
    if not svg_files:
        sections = ["<p>No coverage plots available.</p>"]
    else:
        sections = []
        for svg_path in svg_files:
            # Filenames are "<isolate>.<assembler>.coverage.svg"; show only the
            # isolate name in the section heading.
            label = svg_path.name.split(".", 1)[0]
            svg_markup = read_svg_markup(str(svg_path))
            sections.append(
                f'<h3 style="margin-top:1em;font-size:14px">{label}</h3>\n'
                f'<div style="max-width:600px;margin:0 auto">\n{svg_markup}\n</div>'
            )
    html = "\n".join(
        [
            "<!--",
            "id: reference_coverage_plots",
            'section_name: "Reference Coverage Plots"',
            'description: "Per-sample read coverage depth across the HEV-C1 reference (NC_038504.1)"',
            "-->",
            *sections,
            "",
        ]
    )
    pathlib.Path(coverage_plots_html).write_text(html, encoding="utf-8")


def read_tsv(path: pathlib.Path) -> list[dict[str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: str | None, header: list[str], rows: list[list[object]]) -> None:
    if path is None:
        return
    with pathlib.Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def read_metrics_tsv(metrics_dir: str, file_name: str) -> list[dict[str, str]]:
    staged_path = pathlib.Path(file_name)
    if staged_path.exists():
        return read_tsv(staged_path)
    return read_tsv(pathlib.Path(metrics_dir) / file_name)


def read_staged_group(pattern: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path in sorted(pathlib.Path(".").glob(pattern)):
        rows.extend(read_tsv(path))
    return rows


def conflict_notes(row: dict[str, str], include_status: bool = False) -> str:
    status = row.get("Status", "")
    fields = [
        ("left contigs", row.get("Conflict left contigs", "")),
        ("right contigs", row.get("Conflict right contigs", "")),
        ("left ref interval", row.get("Conflict left ref interval", "")),
        ("right ref interval", row.get("Conflict right ref interval", "")),
        ("left orientation", row.get("Conflict left orientation", "")),
        ("right orientation", row.get("Conflict right orientation", "")),
        ("overlap bp", row.get("Conflict overlap bp", "")),
        ("overlap identity (%)", row.get("Conflict overlap identity (%)", "")),
    ]
    notes = [f"{label}: {value}" for label, value in fields if value]
    if include_status and status and status != "ok":
        notes.insert(0, status)
    return "; ".join(notes)


def parse_conda_versions(env_yml: str, package_names: list[str]) -> dict[str, str]:
    versions: dict[str, str] = {}
    wanted = {name.lower(): name for name in package_names}
    for raw_line in pathlib.Path(env_yml).read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line.startswith("- "):
            continue
        dependency = line[2:].strip()
        if not dependency or dependency.startswith("pip:") or "=" not in dependency:
            continue
        package_name, package_version = dependency.split("=", 1)
        key = package_name.strip().lower()
        if key in wanted:
            versions[wanted[key]] = package_version.strip()
    return versions


def write_locations_tsv(
    locations_tsv: str,
    report_path: str,
    assembly_dir: str,
    contig_id_dir: str,
    draft_dir: str,
    coverage_dir: str,
    metrics_dir: str,
) -> None:
    rows = [
        ["assemblies", assembly_dir, "Per-assembler contigs and draft references"],
        [
            "contig_taxonomy_selection",
            contig_id_dir,
            "Contig-level HEV evidence, broad taxonomy, and contig hit tables",
        ],
        ["draft_references", draft_dir, "Sample-specific draft FASTA files"],
        ["coverage", coverage_dir, "Remap depth, coverage, and consensus outputs"],
        ["metrics", metrics_dir, "Selection tables and per-sample status summaries"],
        ["multiqc_report", report_path, "Rendered MultiQC report for assembly-first recovery"],
    ]
    write_tsv(locations_tsv, ["Artifact", "Relative path", "Description"], rows)


def write_software_versions_tsv(
    software_versions_tsv: str,
    env_yml: str,
    reference_manifest: str,
    classifier: str,
    classifier_db: str,
) -> None:
    package_versions = parse_conda_versions(
        env_yml,
        [
            "megahit",
            "spades",
            "blast",
            "minimap2",
            "kraken2",
            "centrifuge",
            "bwa",
            "samtools",
            "bcftools",
            "pilon",
            "bedtools",
            "python",
            "multiqc",
            "numpy",
        ],
    )
    rows: list[list[str]] = []
    if classifier_db:
        rows.append(
            [
                f"db_{classifier}",
                "database",
                classifier,
                classifier_db,
                "Selected taxonomy-classification database or prefix",
            ]
        )
    for package_name in sorted(package_versions):
        rows.append(
            [
                f"software_{package_name}",
                "software",
                package_name,
                package_versions[package_name],
                "assembly_and_contigs_taxonomy_selection environment dependency",
            ]
        )

    with pathlib.Path(reference_manifest).open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["reference_id"] != "hev_c1_reference":
                continue
            rows.append(
                [
                    "ref_seq_hev_c1",
                    "reference_sequence",
                    row["organism"],
                    row["accession"],
                    row["reference_id"],
                ]
            )

    write_tsv(
        software_versions_tsv,
        ["Entry ID", "Category", "Resource", "Version or accession", "Notes"],
        rows,
    )


def write_taxonomy_summary_tsv(taxonomy_summary_tsv: str, metrics_dir: str) -> None:
    taxonomy_rows = read_staged_group("*.contig_taxonomy.summary.tsv")
    if not taxonomy_rows:
        taxonomy_rows = read_metrics_tsv(metrics_dir, "contig_taxonomy_summary.tsv")
    assembly_source_rows = read_staged_group("*.assembly_summary.tsv")
    if not assembly_source_rows:
        assembly_source_rows = read_metrics_tsv(metrics_dir, "assembly_summary.tsv")
    assembly_rows = {
        (row["Sample"], row["Assembler"]): row
        for row in assembly_source_rows
    }
    include_other_viruses_taxonomy = any(
        row.get("Other viruses taxonomy", "") for row in taxonomy_rows
    )
    rows: list[list[object]] = []
    for row in taxonomy_rows:
        assembly = assembly_rows.get((row["Sample"], row["Assembler"]), {})
        values: list[object] = [
            f"{row['Sample']}__{row['Assembler']}",
            row["Sample"],
            row["Assembler"],
            assembly.get("Contigs", ""),
            assembly.get("Total bp", ""),
            assembly.get("Longest contig bp", ""),
            assembly.get("N50 bp", ""),
            row.get("Rat contigs", ""),
            row.get("Rat bases", ""),
            row.get("Bacteria contigs", ""),
            row.get("Bacteria bases", ""),
            row.get("Archaea contigs", ""),
            row.get("Archaea bases", ""),
            row.get("Hepeviridae contigs", ""),
            row.get("Hepeviridae bases", ""),
            row.get("Other viruses contigs", ""),
            row.get("Other viruses bases", ""),
        ]
        if include_other_viruses_taxonomy:
            values.append(row.get("Other viruses taxonomy", ""))
        rows.append(values)
    header = [
        "Entry ID",
        "Sample",
        "Assembler",
        "All contigs",
        "All total bp",
        "All longest contig bp",
        "All N50 bp",
        "Rat contigs",
        "Rat bases",
        "Bacteria contigs",
        "Bacteria bases",
        "Archaea contigs",
        "Archaea bases",
        "Hepeviridae contigs",
        "Hepeviridae bases",
        "Other viruses contigs",
        "Other viruses bases",
    ]
    if include_other_viruses_taxonomy:
        header.append("Other viruses taxonomy")
    write_tsv(
        taxonomy_summary_tsv,
        header,
        rows,
    )


def write_taxonomy_summary_tsv_for_assembler(
    taxonomy_summary_tsv: str,
    metrics_dir: str,
    assembler_name: str,
) -> None:
    taxonomy_rows = read_staged_group("*.contig_taxonomy.summary.tsv")
    if not taxonomy_rows:
        taxonomy_rows = read_metrics_tsv(metrics_dir, "contig_taxonomy_summary.tsv")
    assembly_source_rows = read_staged_group("*.assembly_summary.tsv")
    if not assembly_source_rows:
        assembly_source_rows = read_metrics_tsv(metrics_dir, "assembly_summary.tsv")
    assembly_rows = {
        (row["Sample"], row["Assembler"]): row
        for row in assembly_source_rows
    }
    filtered_rows = [
        row for row in taxonomy_rows if row.get("Assembler", "") == assembler_name
    ]
    include_other_viruses_taxonomy = any(
        row.get("Other viruses taxonomy", "") for row in filtered_rows
    )
    rows: list[list[object]] = []
    for row in filtered_rows:
        assembly = assembly_rows.get((row["Sample"], row["Assembler"]), {})
        values: list[object] = [
            row["Sample"],
            assembly.get("Contigs", ""),
            assembly.get("Total bp", ""),
            assembly.get("Longest contig bp", ""),
            assembly.get("N50 bp", ""),
            row.get("Rat contigs", ""),
            row.get("Rat bases", ""),
            row.get("Bacteria contigs", ""),
            row.get("Bacteria bases", ""),
            row.get("Archaea contigs", ""),
            row.get("Archaea bases", ""),
            row.get("Hepeviridae contigs", ""),
            row.get("Hepeviridae bases", ""),
            row.get("Other viruses contigs", ""),
            row.get("Other viruses bases", ""),
        ]
        if include_other_viruses_taxonomy:
            values.append(row.get("Other viruses taxonomy", ""))
        rows.append(values)
    header = [
        "Sample",
        "All contigs",
        "All total bp",
        "All longest contig bp",
        "All N50 bp",
        "Rat contigs",
        "Rat bases",
        "Bacteria contigs",
        "Bacteria bases",
        "Archaea contigs",
        "Archaea bases",
        "Hepeviridae contigs",
        "Hepeviridae bases",
        "Other viruses contigs",
        "Other viruses bases",
    ]
    if include_other_viruses_taxonomy:
        header.append("Other viruses taxonomy")
    write_tsv(taxonomy_summary_tsv, header, rows)


def write_contig_summary_tsv(
    contig_summary_tsv: str,
    metrics_dir: str,
    assembler_name: str | None = None,
) -> None:
    draft_rows = read_staged_group("*.draft_summary.tsv")
    if not draft_rows:
        draft_rows = read_metrics_tsv(metrics_dir, "draft_summary.tsv")
    rows: list[list[object]] = []
    for row in draft_rows:
        if assembler_name and row.get("Assembler", "") != assembler_name:
            continue
        entry_id = f"{row['Sample']}__{row['Assembler']}"
        rows.append(
            [
                entry_id,
                row["Sample"],
                row["Assembler"],
                row["Status"],
                row["Selected reference"],
                row["Used contigs"],
                row.get("Placed contigs", ""),
                row.get("Trimmed contig bp used", ""),
                row.get("Reference covered bp", ""),
                row.get("Selected HEV contigs", ""),
                row.get("Selected HEV total bp", ""),
                row.get("Selected HEV longest bp", ""),
                row.get("Selected HEV N50 bp", ""),
                row.get("Maximum reference gap bp", ""),
                row.get("Overlap merges", ""),
                row.get("Overlap conflicts", ""),
                row.get("Discarded ambiguous contigs", ""),
                conflict_notes(row),
                row["Draft length bp"],
            ]
        )
    write_tsv(
        contig_summary_tsv,
        [
            "Entry ID",
            "Sample",
            "Assembler",
            "Status",
            "Selected reference",
            "Used contigs",
            "Placed contigs",
            "Trimmed contig bp used",
            "Reference covered bp",
            "Selected HEV contigs",
            "Selected HEV total bp",
            "Selected HEV longest bp",
            "Selected HEV N50 bp",
            "Maximum reference gap bp",
            "Overlap merges",
            "Overlap conflicts",
            "Discarded ambiguous contigs",
            "Notes",
            "Draft length bp",
        ],
        rows,
    )


def write_assembly_comparison_tsv(
    assembly_comparison_tsv: str,
    metrics_dir: str,
    assembler_name: str | None = None,
) -> None:
    assembly_source_rows = read_staged_group("*.assembly_summary.tsv")
    if not assembly_source_rows:
        assembly_source_rows = read_metrics_tsv(metrics_dir, "assembly_summary.tsv")
    assembly_by_key = {
        (row["Sample"], row["Assembler"]): row
        for row in assembly_source_rows
    }
    draft_rows = read_staged_group("*.draft_summary.tsv")
    if not draft_rows:
        draft_rows = read_metrics_tsv(metrics_dir, "draft_summary.tsv")
    draft_by_key = {
        (row["Sample"], row["Assembler"]): row
        for row in draft_rows
    }
    remap_rows = read_staged_group("*.remap_summary.tsv")
    if not remap_rows:
        remap_rows = read_metrics_tsv(metrics_dir, "remap_summary.tsv")
    remap_by_key = {
        (row["Sample"], row["Assembler"]): row
        for row in remap_rows
    }
    selected_keys = {
        (row["Sample"], row["Selected assembler"])
        for row in read_metrics_tsv(metrics_dir, "selected_candidates.tsv")
    }
    rows: list[list[object]] = []
    all_keys = sorted(set(assembly_by_key) | set(draft_by_key) | set(remap_by_key))
    for key in all_keys:
        assembly = assembly_by_key.get(key, {})
        draft = draft_by_key.get(key, {})
        row = remap_by_key.get(key, {})
        sample, assembler = key
        if assembler_name and assembler != assembler_name:
            continue
        rows.append(
            [
                f"{sample}__{assembler}",
                sample,
                assembler,
                assembly.get("Status", ""),
                assembly.get("Contigs", ""),
                assembly.get("Total bp", ""),
                assembly.get("Longest contig bp", ""),
                assembly.get("N50 bp", ""),
                draft.get("Status", ""),
                draft.get("Selected HEV contigs", ""),
                draft.get("Selected HEV total bp", ""),
                draft.get("Selected HEV longest bp", ""),
                draft.get("Selected HEV N50 bp", ""),
                draft.get("Selected reference", row.get("Selected reference", "")),
                row.get("Selected reference length bp", ""),
                row.get("Reference covered bp", ""),
                row.get("Reference coverage breadth (%)", ""),
                row.get("HEV span bp", ""),
                row.get("Strongest bitscore", ""),
                row.get("Reference mean depth", ""),
                row.get("Draft remapping coverage breadth (%)", ""),
                row.get("Draft remapping mean depth", ""),
                "yes" if key in selected_keys else "no",
                conflict_notes(draft, include_status=True),
            ]
        )
    write_tsv(
        assembly_comparison_tsv,
        [
            "Entry ID",
            "Sample",
            "Assembler",
            "Assembly status",
            "All contigs",
            "All total bp",
            "All longest contig bp",
            "All N50 bp",
            "Draft status",
            "Selected HEV contigs",
            "Selected HEV total bp",
            "Selected HEV longest bp",
            "Selected HEV N50 bp",
            "Selected reference",
            "Selected reference length bp",
            "Reference covered bp",
            "Reference coverage breadth (%)",
            "HEV span bp",
            "Strongest bitscore",
            "Reference mean depth",
            "Draft remapping coverage breadth (%)",
            "Draft remapping mean depth",
            "Selected candidate",
            "Notes",
        ],
        rows,
    )


def write_selection_summary_tsv(selection_summary_tsv: str, metrics_dir: str) -> None:
    selected_rows = read_metrics_tsv(metrics_dir, "selected_candidates.tsv")
    draft_rows = read_staged_group("*.draft_summary.tsv")
    if not draft_rows:
        draft_rows = read_metrics_tsv(metrics_dir, "draft_summary.tsv")
    draft_by_key = {
        (row["Sample"], row["Assembler"]): row
        for row in draft_rows
    }
    rows: list[list[object]] = []
    for row in selected_rows:
        draft = draft_by_key.get((row["Sample"], row["Selected assembler"]), {})
        rows.append(
            [
                f"{row['Sample']}__{row['Selected assembler']}",
                row["Sample"],
                row["Selected assembler"],
                row["Status"],
                row["Selected reference"],
                row.get("Selected reference length bp", ""),
                row.get("Reference covered bp", ""),
                row.get("Reference coverage breadth (%)", ""),
                row["HEV span bp"],
                row["Strongest bitscore"],
                row.get("Reference mean depth", ""),
                row.get("Draft remapping coverage breadth (%)", ""),
                row.get("Draft remapping mean depth", ""),
                conflict_notes(draft),
            ]
        )
    write_tsv(
        selection_summary_tsv,
        [
            "Entry ID",
            "Sample",
            "Selected assembler",
            "Status",
            "Selected reference",
            "Selected reference length bp",
            "Reference covered bp",
            "Reference coverage breadth (%)",
            "HEV span bp",
            "Strongest bitscore",
            "Reference mean depth",
            "Draft remapping coverage breadth (%)",
            "Draft remapping mean depth",
            "Notes",
        ],
        rows,
    )


def assembler_selection_rows(
    metrics_dir: str,
    assembler_name: str,
) -> list[list[object]]:
    selected_rows = read_metrics_tsv(metrics_dir, "selected_candidates.tsv")
    draft_rows = read_staged_group("*.draft_summary.tsv")
    if not draft_rows:
        draft_rows = read_metrics_tsv(metrics_dir, "draft_summary.tsv")
    draft_by_key = {
        (row["Sample"], row["Assembler"]): row
        for row in draft_rows
    }
    rows: list[list[object]] = []
    for row in sorted(
        [item for item in selected_rows if item["Selected assembler"] == assembler_name],
        key=lambda item: item["Sample"],
    ):
        draft = draft_by_key.get((row["Sample"], assembler_name), {})
        rows.append(
            [
                row["Sample"],
                row["Status"],
                row["Selected reference"],
                row.get("Selected reference length bp", ""),
                row.get("Reference covered bp", ""),
                row.get("Reference coverage breadth (%)", ""),
                row["HEV span bp"],
                row["Strongest bitscore"],
                row.get("Reference mean depth", ""),
                row.get("Draft remapping coverage breadth (%)", ""),
                row.get("Draft remapping mean depth", ""),
                conflict_notes(draft),
            ]
        )
    return rows


def write_coverage_summary_tsv(
    coverage_summary_tsv: str,
    metrics_dir: str,
    assembler_name: str | None = None,
) -> None:
    selected_rows = read_metrics_tsv(metrics_dir, "selected_candidates.tsv")
    remap_rows = read_staged_group("*.remap_summary.tsv")
    if not remap_rows:
        remap_rows = read_metrics_tsv(metrics_dir, "remap_summary.tsv")
    coverage_by_key = {
        (row["Sample"], row["Assembler"]): row
        for row in remap_rows
        if row["Sample"] and row["Assembler"]
    }
    rows: list[list[object]] = []
    for row in selected_rows:
        if assembler_name and row["Selected assembler"] != assembler_name:
            continue
        remap = coverage_by_key.get((row["Sample"], row["Selected assembler"]), {})
        rows.append(
            [
                f"{row['Sample']}__{row['Selected assembler']}",
                row["Sample"],
                row["Selected assembler"],
                row["Status"],
                remap.get("Selected reference length bp", ""),
                remap.get("Reference covered bp", ""),
                remap.get("Reference coverage breadth (%)", ""),
                remap.get("Consensus length bp", ""),
                remap.get("Reference mean depth", ""),
                remap.get("Draft remapping coverage breadth (%)", ""),
                remap.get("Draft remapping mean depth", ""),
            ]
        )
    write_tsv(
        coverage_summary_tsv,
        [
            "Entry ID",
            "Sample",
            "Selected assembler",
            "Status",
            "Selected reference length bp",
            "Reference covered bp",
            "Reference coverage breadth (%)",
            "Consensus length bp",
            "Reference mean depth",
            "Draft remapping coverage breadth (%)",
            "Draft remapping mean depth",
        ],
        rows,
    )


def write_host_depleted_read_mapping_coverage_tsv(
    coverage_summary_tsv: str,
) -> None:
    depth_files = sorted(pathlib.Path(".").glob("*.reference.depleted.depth.tsv"))
    if not depth_files:
        return

    rows: list[list[object]] = []
    reference_length = 6965

    for depth_file in depth_files:
        sample_name = depth_file.name.split(".reference.depleted.depth.tsv")[0]

        total_depth = 0
        covered_positions = 0
        max_depth = 0

        with depth_file.open("r", encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 3:
                    continue
                depth = int(fields[2])
                total_depth += depth
                max_depth = max(max_depth, depth)
                if depth > 0:
                    covered_positions += 1

        mean_depth = (total_depth / reference_length) if reference_length else 0.0
        coverage_breadth = (100.0 * covered_positions / reference_length) if reference_length else 0.0

        rows.append(
            [
                sample_name,
                "NC_038504.1",
                reference_length,
                covered_positions,
                round(coverage_breadth, 2),
                round(mean_depth, 2),
                max_depth,
            ]
        )

    write_tsv(
        coverage_summary_tsv,
        [
            "Sample",
            "Reference",
            "Reference length (bp)",
            "Covered bases (bp)",
            "Coverage breadth (%)",
            "Mean depth (x)",
            "Max depth (x)",
        ],
        rows,
    )


def prepare_multiqc_inputs(
    methods_md: str,
    diagram_svg: str,
    reference_manifest: str,
    report_path: str,
    assembly_dir: str,
    contig_id_dir: str,
    draft_dir: str,
    coverage_dir: str,
    metrics_dir: str,
    env_yml: str,
    classifier: str,
    classifier_db: str,
    methods_html: str,
    diagram_html: str,
    coverage_plots_html: str | None,
    locations_tsv: str,
    taxonomy_summary_tsv: str,
    megahit_taxonomy_summary_tsv: str,
    metaspades_taxonomy_summary_tsv: str,
    contig_summary_tsv: str,
    megahit_contig_summary_tsv: str,
    metaspades_contig_summary_tsv: str,
    assembly_comparison_tsv: str,
    megahit_assembly_comparison_tsv: str,
    metaspades_assembly_comparison_tsv: str,
    coverage_summary_tsv: str,
    megahit_coverage_summary_tsv: str,
    metaspades_coverage_summary_tsv: str,
    host_depleted_read_mapping_coverage_tsv: str,
    selection_summary_tsv: str,
    megahit_results_tsv: str,
    metaspades_results_tsv: str,
    software_versions_tsv: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    if coverage_plots_html:
        write_coverage_plots_html(coverage_plots_html)
    write_locations_tsv(
        locations_tsv,
        report_path,
        assembly_dir,
        contig_id_dir,
        draft_dir,
        coverage_dir,
        metrics_dir,
    )
    write_taxonomy_summary_tsv(taxonomy_summary_tsv, metrics_dir)
    write_taxonomy_summary_tsv_for_assembler(
        megahit_taxonomy_summary_tsv,
        metrics_dir,
        "megahit",
    )
    write_taxonomy_summary_tsv_for_assembler(
        metaspades_taxonomy_summary_tsv,
        metrics_dir,
        "metaspades",
    )
    write_contig_summary_tsv(contig_summary_tsv, metrics_dir)
    write_contig_summary_tsv(
        megahit_contig_summary_tsv,
        metrics_dir,
        "megahit",
    )
    write_contig_summary_tsv(
        metaspades_contig_summary_tsv,
        metrics_dir,
        "metaspades",
    )
    write_assembly_comparison_tsv(assembly_comparison_tsv, metrics_dir)
    write_assembly_comparison_tsv(
        megahit_assembly_comparison_tsv,
        metrics_dir,
        "megahit",
    )
    write_assembly_comparison_tsv(
        metaspades_assembly_comparison_tsv,
        metrics_dir,
        "metaspades",
    )
    write_coverage_summary_tsv(coverage_summary_tsv, metrics_dir)
    write_coverage_summary_tsv(
        megahit_coverage_summary_tsv,
        metrics_dir,
        "megahit",
    )
    write_coverage_summary_tsv(
        metaspades_coverage_summary_tsv,
        metrics_dir,
        "metaspades",
    )
    if host_depleted_read_mapping_coverage_tsv:
        write_host_depleted_read_mapping_coverage_tsv(host_depleted_read_mapping_coverage_tsv)
    write_selection_summary_tsv(selection_summary_tsv, metrics_dir)
    assembler_header = [
        "Sample",
        "Status",
        "Selected reference",
        "Selected reference length bp",
        "Reference covered bp",
        "Reference coverage breadth (%)",
        "HEV span bp",
        "Strongest bitscore",
        "Reference mean depth",
        "Draft remapping coverage breadth (%)",
        "Draft remapping mean depth",
        "Notes",
    ]
    write_tsv(
        megahit_results_tsv,
        assembler_header,
        assembler_selection_rows(metrics_dir, "megahit"),
    )
    write_tsv(
        metaspades_results_tsv,
        assembler_header,
        assembler_selection_rows(metrics_dir, "metaspades"),
    )
    write_software_versions_tsv(
        software_versions_tsv,
        env_yml,
        reference_manifest,
        classifier,
        classifier_db,
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    diagram_svg = str(arguments["<diagram_svg>"])
    reference_manifest = str(arguments["<reference_manifest>"])
    report_path = str(arguments["<report_path>"])
    assembly_dir = str(arguments["<assembly_dir>"])
    contig_id_dir = str(arguments["<contig_id_dir>"])
    draft_dir = str(arguments["<draft_dir>"])
    coverage_dir = str(arguments["<coverage_dir>"])
    metrics_dir = str(arguments["<metrics_dir>"])
    env_yml = str(arguments["<env_yml>"])
    classifier = str(arguments["<classifier>"])
    classifier_db = str(arguments["<classifier_db>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    coverage_plots_html = arguments["--coverage-plots-html"] or None
    locations_tsv = require_option(arguments["--locations-tsv"], "--locations-tsv")
    taxonomy_summary_tsv = require_option(arguments["--taxonomy-summary-tsv"], "--taxonomy-summary-tsv")
    megahit_taxonomy_summary_tsv = require_option(
        arguments["--megahit-taxonomy-summary-tsv"],
        "--megahit-taxonomy-summary-tsv",
    )
    metaspades_taxonomy_summary_tsv = arguments["--metaspades-taxonomy-summary-tsv"] or None
    contig_summary_tsv = require_option(arguments["--contig-summary-tsv"], "--contig-summary-tsv")
    megahit_contig_summary_tsv = require_option(
        arguments["--megahit-contig-summary-tsv"],
        "--megahit-contig-summary-tsv",
    )
    metaspades_contig_summary_tsv = arguments["--metaspades-contig-summary-tsv"] or None
    assembly_comparison_tsv = require_option(arguments["--assembly-comparison-tsv"], "--assembly-comparison-tsv")
    megahit_assembly_comparison_tsv = require_option(
        arguments["--megahit-assembly-comparison-tsv"],
        "--megahit-assembly-comparison-tsv",
    )
    metaspades_assembly_comparison_tsv = arguments["--metaspades-assembly-comparison-tsv"] or None
    coverage_summary_tsv = require_option(arguments["--coverage-summary-tsv"], "--coverage-summary-tsv")
    megahit_coverage_summary_tsv = require_option(
        arguments["--megahit-coverage-summary-tsv"],
        "--megahit-coverage-summary-tsv",
    )
    metaspades_coverage_summary_tsv = arguments["--metaspades-coverage-summary-tsv"] or None
    host_depleted_read_mapping_coverage_tsv = arguments["--host-depleted-read-mapping-coverage-tsv"] or None
    selection_summary_tsv = require_option(arguments["--selection-summary-tsv"], "--selection-summary-tsv")
    megahit_results_tsv = require_option(arguments["--megahit-results-tsv"], "--megahit-results-tsv")
    metaspades_results_tsv = arguments["--metaspades-results-tsv"] or None
    software_versions_tsv = require_option(arguments["--software-versions-tsv"], "--software-versions-tsv")

    sys.exit(
        prepare_multiqc_inputs(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            reference_manifest=reference_manifest,
            report_path=report_path,
            assembly_dir=assembly_dir,
            contig_id_dir=contig_id_dir,
            draft_dir=draft_dir,
            coverage_dir=coverage_dir,
            metrics_dir=metrics_dir,
            env_yml=env_yml,
            classifier=classifier,
            classifier_db=classifier_db,
            methods_html=methods_html,
            diagram_html=diagram_html,
            coverage_plots_html=coverage_plots_html,
            locations_tsv=locations_tsv,
            taxonomy_summary_tsv=taxonomy_summary_tsv,
            megahit_taxonomy_summary_tsv=megahit_taxonomy_summary_tsv,
            metaspades_taxonomy_summary_tsv=metaspades_taxonomy_summary_tsv,
            contig_summary_tsv=contig_summary_tsv,
            megahit_contig_summary_tsv=megahit_contig_summary_tsv,
            metaspades_contig_summary_tsv=metaspades_contig_summary_tsv,
            assembly_comparison_tsv=assembly_comparison_tsv,
            megahit_assembly_comparison_tsv=megahit_assembly_comparison_tsv,
            metaspades_assembly_comparison_tsv=metaspades_assembly_comparison_tsv,
            coverage_summary_tsv=coverage_summary_tsv,
            megahit_coverage_summary_tsv=megahit_coverage_summary_tsv,
            metaspades_coverage_summary_tsv=metaspades_coverage_summary_tsv,
            host_depleted_read_mapping_coverage_tsv=host_depleted_read_mapping_coverage_tsv,
            selection_summary_tsv=selection_summary_tsv,
            megahit_results_tsv=megahit_results_tsv,
            metaspades_results_tsv=metaspades_results_tsv,
            software_versions_tsv=software_versions_tsv,
        )
    )
