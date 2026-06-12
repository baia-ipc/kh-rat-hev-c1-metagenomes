#!/usr/bin/env python3
"""
Prepare MultiQC helper inputs for the taxonomy-assembly workflow.

Usage:
    prepare_taxonomy_assembly_multiqc_inputs.py [options] <methods_md>
        <diagram_svg> <reference_manifest> <report_path> <kraken_dir> <reads_dir>
        <assembly_dir> <coverage_dir> <metrics_dir> <env_yml> <classifier>
        <classifier_db>

Arguments:
    <methods_md>         Methods paragraph file for the workflow.
    <diagram_svg>        SVG diagram to embed into the report.
    <reference_manifest> Active reference manifest for provenance.
    <report_path>        Run-relative path of the MultiQC report.
    <kraken_dir>         Run-relative classifier output directory.
    <reads_dir>          Run-relative extracted-read directory.
    <assembly_dir>       Run-relative assembly output directory.
    <coverage_dir>       Run-relative coverage output directory.
    <metrics_dir>        Run-relative metrics directory.
    <env_yml>            Conda environment file used for the workflow.
    <classifier>         Selected classifier backend.
    <classifier_db>      Selected classifier database path or prefix.

Options:
    -m --methods-html PATH              Write the HTML methods section to PATH.
    -d --diagram-html PATH              Write the HTML diagram section to PATH.
    -l --locations-tsv PATH             Write the output-locations TSV to PATH.
    -e --extraction-summary-tsv PATH    Write the viral-read extraction summary TSV to PATH.
    -r --readset-summary-tsv PATH       Write the polished readset summary TSV to PATH.
    -x --taxonomy-summary-tsv PATH      Write the taxonomy category summary TSV to PATH.
    -a --assembly-comparison-tsv PATH   Write the assembler comparison TSV to PATH.
    --megahit-assembly-comparison-tsv PATH
                                         Write the megahit assembler comparison TSV to PATH.
    --metaspades-assembly-comparison-tsv PATH
                                         Write the metaspades assembler comparison TSV to PATH.
    -c --coverage-summary-tsv PATH      Write the coverage summary TSV to PATH.
    --megahit-coverage-summary-tsv PATH Write the megahit coverage summary TSV to PATH.
    --metaspades-coverage-summary-tsv PATH
                                         Write the metaspades coverage summary TSV to PATH.
    -s --selection-summary-tsv PATH     Write the selected-candidate TSV to PATH.
    --megahit-results-tsv PATH          Write the megahit final-results TSV to PATH.
    --metaspades-results-tsv PATH       Write the metaspades final-results TSV to PATH.
    -w --software-versions-tsv PATH     Write the versions TSV to PATH.
    -v --verbose                        Enable verbose logging.
    -q --quiet                          Suppress log output.
    -V --version                        Show the script version and exit.
    -h --help                           Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys
from collections import defaultdict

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
                'description: "Compact computational summary of taxonomy, '
                'assembly, and consensus recovery"'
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
                'description: "Workflow diagram showing classification, '
                'assembly comparison, and consensus recovery"'
            ),
            "-->",
            '<div style="max-width: 1200px; margin: 0 auto;">',
            svg_markup,
            "</div>",
            "",
        ]
    )
    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


def read_tsv(path: pathlib.Path) -> list[dict[str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_staged_group(pattern: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path in sorted(pathlib.Path(".").glob(pattern)):
        rows.extend(read_tsv(path))
    return rows


def write_tsv(path: str, header: list[str], rows: list[list[object]]) -> None:
    with pathlib.Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def write_locations_tsv(
    locations_tsv: str,
    report_path: str,
    kraken_dir: str,
    reads_dir: str,
    assembly_dir: str,
    coverage_dir: str,
    metrics_dir: str,
) -> None:
    rows = [
        ["classifier_outputs", kraken_dir, "Raw classifier reports and summaries"],
        [
            "extracted_reads",
            reads_dir,
            "Classifier-enriched paired reads used for assembly",
        ],
        ["assemblies", assembly_dir, "Per-assembler contigs and draft references"],
        ["coverage", coverage_dir, "Remap depth, coverage, and consensus outputs"],
        ["metrics", metrics_dir, "Selection tables and per-sample status summaries"],
        ["multiqc_report", report_path, "Rendered MultiQC report for taxonomy assembly"],
    ]
    write_tsv(locations_tsv, ["Artifact", "Relative path", "Description"], rows)


def parse_conda_versions(
    env_yml: str, package_names: list[str]
) -> dict[str, str]:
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
            "kraken2",
            "centrifuge",
            "megahit",
            "spades",
            "blast",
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
                "taxonomy_assembly environment dependency",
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


def as_int(value: str | None) -> int:
    try:
        return int(float(value or ""))
    except ValueError:
        return 0


def as_float(value: str | None) -> float:
    try:
        return float(value or "")
    except ValueError:
        return 0.0


def status_rank(status: str) -> int:
    if status == "ok":
        return 0
    if status == "low_coverage_genome":
        return 1
    return 2


def remap_sort_key(row: dict[str, str]) -> tuple[object, ...]:
    return (
        status_rank(row.get("Status", "")),
        -as_float(row.get("Strongest bitscore")),
        -as_int(row.get("HEV span bp")),
        -as_float(row.get("Reference coverage breadth (%)")),
        -as_float(row.get("Reference mean depth")),
        0 if row.get("Assembler") == "megahit" else 1,
    )


def choose_draft_candidate(rows: list[dict[str, str]]) -> dict[str, str] | None:
    if not rows:
        return None
    ok_rows = [row for row in rows if row.get("Status") == "ok"]
    if ok_rows:
        return max(ok_rows, key=lambda row: as_int(row.get("Draft length bp")))
    ambiguous_rows = [
        row for row in rows if row.get("Status") == "ambiguous_hev_contigs"
    ]
    if ambiguous_rows:
        return ambiguous_rows[0]
    return rows[0]


def build_selection_records(
    classifier_rows: list[dict[str, str]],
    draft_rows: list[dict[str, str]],
    remap_rows: list[dict[str, str]],
    selected_rows: list[dict[str, str]],
) -> list[dict[str, str]]:
    if selected_rows:
        return sorted(
            [
                {
                    "Sample": row.get("Sample", ""),
                    "Selected assembler": row.get("Selected assembler", ""),
                    "Status": row.get("Status", ""),
                    "Selected reference": row.get("Selected reference", ""),
                    "Selected reference length bp": row.get("Selected reference length bp", ""),
                    "Reference covered bp": row.get("Reference covered bp", ""),
                    "Reference coverage breadth (%)": row.get(
                        "Reference coverage breadth (%)", ""
                    ),
                    "HEV span bp": row.get("HEV span bp", ""),
                    "Strongest bitscore": row.get("Strongest bitscore", ""),
                    "Reference mean depth": row.get("Reference mean depth", ""),
                    "Draft remapping coverage breadth (%)": row.get(
                        "Draft remapping coverage breadth (%)", ""
                    ),
                    "Draft remapping mean depth": row.get(
                        "Draft remapping mean depth", ""
                    ),
                    "Draft FASTA": row.get("Draft FASTA", ""),
                    "Consensus FASTA": row.get("Consensus FASTA", ""),
                    "BAM": row.get("BAM", ""),
                    "Depth TSV": row.get("Depth TSV", ""),
                    "Coverage TSV": row.get("Coverage TSV", ""),
                }
                for row in selected_rows
            ],
            key=lambda row: (row["Sample"], row["Selected assembler"]),
        )

    sample_ids = sorted(
        {
            row.get("Sample", "")
            for row in classifier_rows + draft_rows + remap_rows + selected_rows
            if row.get("Sample", "")
        }
    )
    selected_by_sample = {row["Sample"]: row for row in selected_rows}
    draft_by_sample: dict[str, list[dict[str, str]]] = defaultdict(list)
    remap_by_sample: dict[str, list[dict[str, str]]] = defaultdict(list)
    classifier_by_sample = {row["Sample"]: row for row in classifier_rows}

    for row in draft_rows:
        draft_by_sample[row["Sample"]].append(row)
    for row in remap_rows:
        remap_by_sample[row["Sample"]].append(row)

    selection_records: list[dict[str, str]] = []
    for sample_id in sample_ids:
        selected = selected_by_sample.get(sample_id)
        if selected is not None:
            selection_records.append(
                {
                    "Sample": sample_id,
                    "Selected assembler": selected.get("Selected assembler", ""),
                    "Status": selected.get("Status", ""),
                    "Selected reference": selected.get("Selected reference", ""),
                    "Selected reference length bp": selected.get("Selected reference length bp", ""),
                    "Reference covered bp": selected.get("Reference covered bp", ""),
                    "Reference coverage breadth (%)": selected.get(
                        "Reference coverage breadth (%)", ""
                    ),
                    "HEV span bp": selected.get("HEV span bp", ""),
                    "Strongest bitscore": selected.get("Strongest bitscore", ""),
                    "Reference mean depth": selected.get("Reference mean depth", ""),
                    "Draft remapping coverage breadth (%)": selected.get(
                        "Draft remapping coverage breadth (%)", ""
                    ),
                    "Draft remapping mean depth": selected.get(
                        "Draft remapping mean depth", ""
                    ),
                    "Draft FASTA": selected.get("Draft FASTA", ""),
                    "Consensus FASTA": selected.get("Consensus FASTA", ""),
                    "BAM": selected.get("BAM", ""),
                    "Depth TSV": selected.get("Depth TSV", ""),
                    "Coverage TSV": selected.get("Coverage TSV", ""),
                }
            )
            continue

        remap_candidates = remap_by_sample.get(sample_id, [])
        if remap_candidates:
            best = sorted(remap_candidates, key=remap_sort_key)[0]
            selection_records.append(
                {
                    "Sample": sample_id,
                    "Selected assembler": best.get("Assembler", ""),
                    "Status": best.get("Status", ""),
                    "Selected reference": best.get("Selected reference", ""),
                    "Selected reference length bp": best.get("Selected reference length bp", ""),
                    "Reference covered bp": best.get("Reference covered bp", ""),
                    "Reference coverage breadth (%)": best.get(
                        "Reference coverage breadth (%)", ""
                    ),
                    "HEV span bp": best.get("HEV span bp", ""),
                    "Strongest bitscore": best.get("Strongest bitscore", ""),
                    "Reference mean depth": best.get("Reference mean depth", ""),
                    "Draft remapping coverage breadth (%)": best.get(
                        "Draft remapping coverage breadth (%)", ""
                    ),
                    "Draft remapping mean depth": best.get(
                        "Draft remapping mean depth", ""
                    ),
                    "Draft FASTA": best.get("Draft FASTA", ""),
                    "Consensus FASTA": best.get("Consensus FASTA", ""),
                    "BAM": best.get("BAM", ""),
                    "Depth TSV": best.get("Depth TSV", ""),
                    "Coverage TSV": best.get("Coverage TSV", ""),
                }
            )
            continue

        fallback = choose_draft_candidate(draft_by_sample.get(sample_id, []))
        if fallback is not None:
            selection_records.append(
                {
                    "Sample": sample_id,
                    "Selected assembler": fallback.get("Assembler", ""),
                    "Status": fallback.get("Status", "no_hev_contig"),
                    "Selected reference": fallback.get("Selected reference", ""),
                    "Selected reference length bp": fallback.get(
                        "Selected reference length bp", ""
                    ),
                    "Reference covered bp": fallback.get("Reference covered bp", ""),
                    "Reference coverage breadth (%)": "",
                    "HEV span bp": "",
                    "Strongest bitscore": "",
                    "Reference mean depth": "",
                    "Draft remapping coverage breadth (%)": "",
                    "Draft remapping mean depth": "",
                    "Draft FASTA": fallback.get("Draft FASTA", ""),
                    "Consensus FASTA": "",
                    "BAM": "",
                    "Depth TSV": "",
                    "Coverage TSV": "",
                }
            )
            continue

        classifier_status = classifier_by_sample.get(sample_id, {}).get("Status", "")
        final_status = (
            "no_viral_reads" if classifier_status == "no_viral_reads" else "no_hev_contig"
        )
        selection_records.append(
            {
                "Sample": sample_id,
                "Selected assembler": "",
                "Status": final_status,
                "Selected reference": "",
                "Selected reference length bp": "",
                "Reference covered bp": "",
                "Reference coverage breadth (%)": "",
                "HEV span bp": "",
                "Strongest bitscore": "",
                "Reference mean depth": "",
                "Draft remapping coverage breadth (%)": "",
                "Draft remapping mean depth": "",
                "Draft FASTA": "",
                "Consensus FASTA": "",
                "BAM": "",
                "Depth TSV": "",
                "Coverage TSV": "",
            }
        )

    return selection_records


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
    notes: list[str] = []
    for label, value in fields:
        cleaned = value.strip()
        if not cleaned:
            continue
        if label in {"overlap bp", "overlap identity (%)"} and cleaned in {
            "0",
            "0.0",
            "0.00",
        }:
            continue
        notes.append(f"{label}: {cleaned}")
    if include_status and status and status != "ok":
        notes.insert(0, status)
    return "; ".join(notes)


def build_assembly_rows(
    assembly_rows: list[dict[str, str]],
    draft_rows: list[dict[str, str]],
    remap_rows: list[dict[str, str]],
    selection_records: list[dict[str, str]],
) -> list[list[object]]:
    draft_by_key = {(row["Sample"], row["Assembler"]): row for row in draft_rows}
    remap_by_key = {(row["Sample"], row["Assembler"]): row for row in remap_rows}
    selected_keys = {
        (row["Sample"], row["Selected assembler"])
        for row in selection_records
        if row.get("Selected assembler")
    }

    rows: list[list[object]] = []
    for row in sorted(assembly_rows, key=lambda item: (item["Sample"], item["Assembler"])):
        sample = row["Sample"]
        assembler = row["Assembler"]
        key = (sample, assembler)
        draft = draft_by_key.get(key, {})
        remap = remap_by_key.get(key, {})
        rows.append(
            [
                f"{sample}__{assembler}",
                sample,
                assembler,
                row.get("Status", ""),
                row.get("Contigs", ""),
                row.get("Total bp", ""),
                row.get("Longest contig bp", ""),
                row.get("N50 bp", ""),
                draft.get("Status", ""),
                draft.get("Selected reference", remap.get("Selected reference", "")),
                draft.get("Draft length bp", remap.get("Draft length bp", "")),
                remap.get("Reference mean depth", ""),
                remap.get("Reference coverage breadth (%)", ""),
                remap.get("Draft remapping coverage breadth (%)", ""),
                "yes" if key in selected_keys else "no",
                conflict_notes(draft, include_status=True),
            ]
        )
    return rows


def selection_rows_for_tsv(
    selection_records: list[dict[str, str]],
    draft_rows: list[dict[str, str]],
) -> list[list[object]]:
    draft_by_key = {(row["Sample"], row["Assembler"]): row for row in draft_rows}
    rows: list[list[object]] = []
    for row in selection_records:
        draft = draft_by_key.get(
            (row["Sample"], row["Selected assembler"]),
            {},
        )
        rows.append(
            [
                f"{row['Sample']}__{row['Selected assembler']}",
                row["Sample"],
                row["Selected assembler"],
                row["Status"],
                row["Selected reference"],
                row["Selected reference length bp"],
                row["Reference covered bp"],
                row["Reference coverage breadth (%)"],
                row["HEV span bp"],
                row["Strongest bitscore"],
                row["Reference mean depth"],
                row["Draft remapping coverage breadth (%)"],
                row["Draft remapping mean depth"],
                conflict_notes(draft),
                row["Draft FASTA"],
                row["Consensus FASTA"],
                row["BAM"],
                row["Depth TSV"],
                row["Coverage TSV"],
            ]
        )
    return rows


def filter_selection_records(
    selection_records: list[dict[str, str]],
    assembler_name: str,
) -> list[dict[str, str]]:
    return [
        row
        for row in selection_records
        if row["Selected assembler"] == assembler_name
    ]


def assembler_results_rows_for_tsv(
    selection_records: list[dict[str, str]],
    draft_rows: list[dict[str, str]],
    assembler_name: str,
) -> list[list[object]]:
    draft_by_key = {(row["Sample"], row["Assembler"]): row for row in draft_rows}
    rows: list[list[object]] = []
    for row in sorted(
        [record for record in selection_records if record["Selected assembler"] == assembler_name],
        key=lambda item: item["Sample"],
    ):
        draft = draft_by_key.get((row["Sample"], assembler_name), {})
        rows.append(
            [
                row["Sample"],
                row["Status"],
                row["Selected reference"],
                row["Selected reference length bp"],
                row["Reference covered bp"],
                row["Reference coverage breadth (%)"],
                row["HEV span bp"],
                row["Strongest bitscore"],
                row["Reference mean depth"],
                row["Draft remapping coverage breadth (%)"],
                row["Draft remapping mean depth"],
                conflict_notes(draft),
            ]
        )
    return rows


def coverage_rows_for_tsv(
    selection_records: list[dict[str, str]],
    draft_rows: list[dict[str, str]],
    assembler_name: str | None = None,
) -> list[list[object]]:
    draft_by_key = {(row["Sample"], row["Assembler"]): row for row in draft_rows}
    rows: list[list[object]] = []
    for row in sorted(
        selection_records,
        key=lambda item: (item["Sample"], item["Selected assembler"]),
    ):
        if assembler_name and row["Selected assembler"] != assembler_name:
            continue
        draft = draft_by_key.get((row["Sample"], row["Selected assembler"]), {})
        rows.append(
            [
                row["Sample"],
                row["Status"],
                row["Selected reference"],
                row["Selected reference length bp"],
                row["Reference covered bp"],
                row["Reference coverage breadth (%)"],
                row["HEV span bp"],
                row["Strongest bitscore"],
                row["Reference mean depth"],
                row["Draft remapping coverage breadth (%)"],
                row["Draft remapping mean depth"],
                conflict_notes(draft),
                row["Consensus FASTA"],
                row["BAM"],
                row["Depth TSV"],
                row["Coverage TSV"],
            ]
        )
    return rows


def filtered_assembly_rows_for_tsv(
    assembly_rows: list[dict[str, str]],
    draft_rows: list[dict[str, str]],
    remap_rows: list[dict[str, str]],
    selection_records: list[dict[str, str]],
    assembler_name: str,
) -> list[list[object]]:
    draft_by_key = {(row["Sample"], row["Assembler"]): row for row in draft_rows}
    remap_by_key = {(row["Sample"], row["Assembler"]): row for row in remap_rows}
    rows: list[list[object]] = []
    for row in sorted(assembly_rows, key=lambda item: (item["Sample"], item["Assembler"])):
        sample = row["Sample"]
        assembler = row["Assembler"]
        if assembler != assembler_name:
            continue
        draft = draft_by_key.get((sample, assembler), {})
        remap = remap_by_key.get((sample, assembler), {})
        rows.append(
            [
                sample,
                row.get("Contigs", ""),
                row.get("Total bp", ""),
                row.get("Longest contig bp", ""),
                row.get("N50 bp", ""),
                draft.get("Status", ""),
                draft.get("Draft length bp", remap.get("Draft length bp", "")),
                remap.get("Reference mean depth", ""),
                remap.get("Reference coverage breadth (%)", ""),
                remap.get("Draft remapping coverage breadth (%)", ""),
                conflict_notes(draft, include_status=True),
            ]
        )
    return rows


def extraction_rows_for_tsv(
    classifier_rows: list[dict[str, str]]
) -> list[list[object]]:
    rows: list[list[object]] = []
    for row in sorted(classifier_rows, key=lambda item: item.get("Sample", "")):
        rows.append(
            [
                row.get("Sample", ""),
                row.get("Classifier", ""),
                row.get("Total pairs", ""),
                row.get("Classified pairs", ""),
                row.get("Retained pairs", ""),
                row.get("Retained pairs (%)", ""),
                row.get("Retained bases", ""),
                row.get("Status", ""),
            ]
        )
    return rows


def readset_rows_for_tsv(
    classifier_rows: list[dict[str, str]]
) -> list[list[object]]:
    rows: list[list[object]] = []
    for row in sorted(classifier_rows, key=lambda item: item.get("Sample", "")):
        rows.append(
            [
                row.get("Sample", ""),
                row.get("Classifier", ""),
                row.get("Retained pairs", ""),
                row.get("Retained reads", ""),
                row.get("Retained bases", ""),
                row.get("Longest retained read bp", ""),
                row.get("Status", ""),
            ]
        )
    return rows


def taxonomy_rows_for_tsv(
    classifier_rows: list[dict[str, str]],
    include_other_viruses_taxonomy: bool = False,
) -> list[list[object]]:
    rows: list[list[object]] = []
    for row in sorted(classifier_rows, key=lambda item: item.get("Sample", "")):
        values: list[object] = [
            row.get("Sample", ""),
            row.get("Classifier", ""),
            row.get("Human reads", ""),
            row.get("Human bases", ""),
            row.get("Bacteria reads", ""),
            row.get("Bacteria bases", ""),
            row.get("Archaea reads", ""),
            row.get("Archaea bases", ""),
            row.get("Hepeviridae reads", ""),
            row.get("Hepeviridae bases", ""),
            row.get("Other viruses reads", ""),
            row.get("Other viruses bases", ""),
        ]
        if include_other_viruses_taxonomy:
            values.append(row.get("Other viruses taxonomy", ""))
        rows.append(values)
    return rows


def prepare_taxonomy_assembly_multiqc_inputs(
    methods_md: str,
    diagram_svg: str,
    reference_manifest: str,
    report_path: str,
    kraken_dir: str,
    reads_dir: str,
    assembly_dir: str,
    coverage_dir: str,
    metrics_dir: str,
    env_yml: str,
    classifier: str,
    classifier_db: str,
    methods_html: str,
    diagram_html: str,
    locations_tsv: str,
    extraction_summary_tsv: str,
    readset_summary_tsv: str,
    taxonomy_summary_tsv: str,
    assembly_comparison_tsv: str,
    megahit_assembly_comparison_tsv: str,
    metaspades_assembly_comparison_tsv: str,
    coverage_summary_tsv: str,
    megahit_coverage_summary_tsv: str,
    metaspades_coverage_summary_tsv: str,
    selection_summary_tsv: str,
    megahit_results_tsv: str,
    metaspades_results_tsv: str,
    software_versions_tsv: str,
) -> int:
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    write_locations_tsv(
        locations_tsv,
        report_path,
        kraken_dir,
        reads_dir,
        assembly_dir,
        coverage_dir,
        metrics_dir,
    )

    classifier_rows = read_staged_group(f"*.{classifier}.summary.tsv")
    if not classifier_rows:
        classifier_rows = read_tsv(pathlib.Path("classifier_summary.tsv"))
    assembly_rows = read_staged_group("*.assembly_summary.tsv")
    if not assembly_rows:
        assembly_rows = read_tsv(pathlib.Path("assembly_summary.tsv"))
    draft_rows = read_staged_group("*.draft_summary.tsv")
    if not draft_rows:
        draft_rows = read_tsv(pathlib.Path("draft_summary.tsv"))
    remap_rows = read_staged_group("*.remap_summary.tsv")
    if not remap_rows:
        remap_rows = read_tsv(pathlib.Path("remap_summary.tsv"))
    selected_rows = read_tsv(pathlib.Path("selected_candidates.tsv"))

    selection_records = build_selection_records(
        classifier_rows, draft_rows, remap_rows, selected_rows
    )

    write_tsv(
        extraction_summary_tsv,
        [
            "Sample",
            "Classifier",
            "Total pairs",
            "Classified pairs",
            "Retained pairs",
            "Retained pairs (%)",
            "Retained bases",
            "Status",
        ],
        extraction_rows_for_tsv(classifier_rows),
    )

    write_tsv(
        readset_summary_tsv,
        [
            "Sample",
            "Classifier",
            "Retained pairs",
            "Retained reads",
            "Retained bases",
            "Longest retained read bp",
            "Status",
        ],
        readset_rows_for_tsv(classifier_rows),
    )

    include_other_viruses_taxonomy = any(
        row.get("Other viruses taxonomy", "") for row in classifier_rows
    )
    taxonomy_header = [
        "Sample",
        "Classifier",
        "Human reads",
        "Human bases",
        "Bacteria reads",
        "Bacteria bases",
        "Archaea reads",
        "Archaea bases",
        "Hepeviridae reads",
        "Hepeviridae bases",
        "Other viruses reads",
        "Other viruses bases",
    ]
    if include_other_viruses_taxonomy:
        taxonomy_header.append("Other viruses taxonomy")
    write_tsv(
        taxonomy_summary_tsv,
        taxonomy_header,
        taxonomy_rows_for_tsv(
            classifier_rows,
            include_other_viruses_taxonomy=include_other_viruses_taxonomy,
        ),
    )

    assembly_header = [
        "Entry ID",
        "Sample",
        "Assembler",
        "Assembly status",
        "Contigs",
        "Total bp",
        "Longest contig bp",
        "N50 bp",
        "Draft status",
        "Selected reference",
        "Draft length bp",
        "Reference mean depth",
        "Reference coverage breadth (%)",
        "Draft remapping coverage breadth (%)",
        "Selected candidate",
        "Notes",
    ]
    write_tsv(
        assembly_comparison_tsv,
        assembly_header,
        build_assembly_rows(
            assembly_rows, draft_rows, remap_rows, selection_records
        ),
    )
    write_tsv(
        megahit_assembly_comparison_tsv,
        [
            "Sample",
            "Contigs",
            "Total bp",
            "Longest contig bp",
            "N50 bp",
            "Draft status",
            "Draft length bp",
            "Reference mean depth",
            "Reference coverage breadth (%)",
            "Draft remapping coverage breadth (%)",
            "Notes",
        ],
        filtered_assembly_rows_for_tsv(
            assembly_rows,
            draft_rows,
            remap_rows,
            selection_records,
            "megahit",
        ),
    )
    write_tsv(
        metaspades_assembly_comparison_tsv,
        [
            "Sample",
            "Contigs",
            "Total bp",
            "Longest contig bp",
            "N50 bp",
            "Draft status",
            "Draft length bp",
            "Reference mean depth",
            "Reference coverage breadth (%)",
            "Draft remapping coverage breadth (%)",
            "Notes",
        ],
        filtered_assembly_rows_for_tsv(
            assembly_rows,
            draft_rows,
            remap_rows,
            selection_records,
            "metaspades",
        ),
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
            "Draft FASTA",
            "Consensus FASTA",
            "BAM",
            "Depth TSV",
            "Coverage TSV",
        ],
        selection_rows_for_tsv(selection_records, draft_rows),
    )

    coverage_header = [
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
        "Consensus FASTA",
        "BAM",
        "Depth TSV",
        "Coverage TSV",
    ]
    write_tsv(
        coverage_summary_tsv,
        coverage_header,
        coverage_rows_for_tsv(selection_records, draft_rows),
    )
    write_tsv(
        megahit_coverage_summary_tsv,
        coverage_header,
        coverage_rows_for_tsv(selection_records, draft_rows, "megahit"),
    )
    write_tsv(
        metaspades_coverage_summary_tsv,
        coverage_header,
        coverage_rows_for_tsv(selection_records, draft_rows, "metaspades"),
    )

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
        assembler_results_rows_for_tsv(selection_records, draft_rows, "megahit"),
    )
    write_tsv(
        metaspades_results_tsv,
        assembler_header,
        assembler_results_rows_for_tsv(selection_records, draft_rows, "metaspades"),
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
    kraken_dir = str(arguments["<kraken_dir>"])
    reads_dir = str(arguments["<reads_dir>"])
    assembly_dir = str(arguments["<assembly_dir>"])
    coverage_dir = str(arguments["<coverage_dir>"])
    metrics_dir = str(arguments["<metrics_dir>"])
    env_yml = str(arguments["<env_yml>"])
    classifier = str(arguments["<classifier>"])
    classifier_db = str(arguments["<classifier_db>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    locations_tsv = require_option(arguments["--locations-tsv"], "--locations-tsv")
    extraction_summary_tsv = require_option(
        arguments["--extraction-summary-tsv"], "--extraction-summary-tsv"
    )
    readset_summary_tsv = require_option(
        arguments["--readset-summary-tsv"], "--readset-summary-tsv"
    )
    taxonomy_summary_tsv = require_option(
        arguments["--taxonomy-summary-tsv"], "--taxonomy-summary-tsv"
    )
    assembly_comparison_tsv = require_option(
        arguments["--assembly-comparison-tsv"], "--assembly-comparison-tsv"
    )
    megahit_assembly_comparison_tsv = require_option(
        arguments["--megahit-assembly-comparison-tsv"],
        "--megahit-assembly-comparison-tsv",
    )
    metaspades_assembly_comparison_tsv = require_option(
        arguments["--metaspades-assembly-comparison-tsv"],
        "--metaspades-assembly-comparison-tsv",
    )
    coverage_summary_tsv = require_option(
        arguments["--coverage-summary-tsv"], "--coverage-summary-tsv"
    )
    megahit_coverage_summary_tsv = require_option(
        arguments["--megahit-coverage-summary-tsv"],
        "--megahit-coverage-summary-tsv",
    )
    metaspades_coverage_summary_tsv = require_option(
        arguments["--metaspades-coverage-summary-tsv"],
        "--metaspades-coverage-summary-tsv",
    )
    selection_summary_tsv = require_option(
        arguments["--selection-summary-tsv"], "--selection-summary-tsv"
    )
    megahit_results_tsv = require_option(
        arguments["--megahit-results-tsv"], "--megahit-results-tsv"
    )
    metaspades_results_tsv = require_option(
        arguments["--metaspades-results-tsv"], "--metaspades-results-tsv"
    )
    software_versions_tsv = require_option(
        arguments["--software-versions-tsv"], "--software-versions-tsv"
    )

    sys.exit(
        prepare_taxonomy_assembly_multiqc_inputs(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            reference_manifest=reference_manifest,
            report_path=report_path,
            kraken_dir=kraken_dir,
            reads_dir=reads_dir,
            assembly_dir=assembly_dir,
            coverage_dir=coverage_dir,
            metrics_dir=metrics_dir,
            env_yml=env_yml,
            classifier=classifier,
            classifier_db=classifier_db,
            methods_html=methods_html,
            diagram_html=diagram_html,
            locations_tsv=locations_tsv,
            extraction_summary_tsv=extraction_summary_tsv,
            readset_summary_tsv=readset_summary_tsv,
            taxonomy_summary_tsv=taxonomy_summary_tsv,
            assembly_comparison_tsv=assembly_comparison_tsv,
            megahit_assembly_comparison_tsv=megahit_assembly_comparison_tsv,
            metaspades_assembly_comparison_tsv=metaspades_assembly_comparison_tsv,
            coverage_summary_tsv=coverage_summary_tsv,
            megahit_coverage_summary_tsv=megahit_coverage_summary_tsv,
            metaspades_coverage_summary_tsv=metaspades_coverage_summary_tsv,
            selection_summary_tsv=selection_summary_tsv,
            megahit_results_tsv=megahit_results_tsv,
            metaspades_results_tsv=metaspades_results_tsv,
            software_versions_tsv=software_versions_tsv,
        )
    )
