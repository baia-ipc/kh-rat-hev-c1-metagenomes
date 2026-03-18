#!/usr/bin/env python3
"""
Prepare MultiQC helper inputs for the host-depletion workflow.

Usage:
    prepare_host_depletion_multiqc_inputs.py [options] <methods_md> <diagram_svg> <reference_manifest> <runtime_root> <report_path> <bam_dir> <clean_reads_dir> <metrics_dir> <host_depletion_env_yml> <rat_reference_id> <human_reference_id>

Arguments:
    <methods_md>              Methods paragraph file for the workflow.
    <diagram_svg>             SVG diagram to embed into the report.
    <reference_manifest>      Staged reference manifest consumed by the workflow.
    <runtime_root>            Run root used to resolve runtime-relative paths.
    <report_path>             Run-relative path of the MultiQC report.
    <bam_dir>                 Run-relative BAM output directory.
    <clean_reads_dir>         Run-relative clean-read output directory.
    <metrics_dir>             Run-relative metrics directory.
    <host_depletion_env_yml>  Conda environment file used for the workflow.
    <rat_reference_id>        Reference ID used for rat removal.
    <human_reference_id>      Reference ID used for human removal.

Options:
    -m --methods-html PATH            Write the HTML methods section to PATH.
    -d --diagram-html PATH            Write the HTML diagram section to PATH.
    -l --locations-tsv PATH           Write the output-locations TSV to PATH.
    -a --accounting-tsv PATH          Write the read-accounting TSV to PATH.
    -n --nucleotide-accounting-tsv PATH
                                      Write the nucleotide-accounting TSV to PATH.
    -s --software-versions-tsv PATH   Write the versions TSV to PATH.
    -v --verbose                      Enable verbose logging.
    -q --quiet                        Suppress log output.
    -V --version                      Show the script version and exit.
    -h --help                         Show this help message and exit.
"""

from __future__ import annotations

import csv
import gzip
import json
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


def write_methods_html(methods_md: str, methods_html: str) -> None:
    methods_text = pathlib.Path(methods_md).read_text(encoding="utf-8").strip()
    html = (
        "<!--\n"
        "id: methods_summary\n"
        'section_name: "Methods summary"\n'
        'description: "Compact computational summary of host depletion"\n'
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
        'description: "Workflow diagram showing host depletion and its '
        'immediate context"\n'
        "-->\n"
        '<div style="max-width: 1200px; margin: 0 auto;">\n'
        f"{svg_markup}\n"
        "</div>\n"
    )
    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


def write_locations_tsv(
    locations_tsv: str,
    report_path: str,
    bam_dir: str,
    clean_reads_dir: str,
    metrics_dir: str,
) -> None:
    rows = [
        ["audit_bams", bam_dir, "Sorted audit BAMs and indexes for rat and human filtering"],
        ["clean_reads", clean_reads_dir, "Rat- and human-depleted paired FASTQ files"],
        ["metrics", metrics_dir, "Validated manifests, stage summaries, and read-accounting tables"],
        ["multiqc_report", report_path, "Rendered MultiQC report for the host-depletion workflow"],
    ]
    with pathlib.Path(locations_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Artifact", "Relative path", "Description"])
        writer.writerows(rows)


def sample_id_from_fastp_json(path_str: str) -> str:
    return pathlib.Path(path_str).name.replace(".fastp.json", "")


def resolve_runtime_path(runtime_root: str, path_str: str) -> pathlib.Path:
    path = pathlib.Path(path_str)
    if path.is_absolute():
        return path
    return pathlib.Path(runtime_root) / path


def trimmed_summary_by_sample(
    fastp_jsons: list[str],
) -> dict[str, dict[str, int]]:
    counts: dict[str, dict[str, int]] = {}
    for path_str in fastp_jsons:
        payload = json.loads(pathlib.Path(path_str).read_text(encoding="utf-8"))
        sample_id = sample_id_from_fastp_json(path_str)
        after_filtering = payload["summary"]["after_filtering"]
        counts[sample_id] = {
            "pairs": int(after_filtering["total_reads"]) // 2,
            "bases": int(after_filtering["total_bases"]),
        }
    return counts


def stage_counts_by_sample(paths: list[str]) -> dict[str, dict[str, object]]:
    payloads: dict[str, dict[str, object]] = {}
    for path_str in paths:
        payload = json.loads(pathlib.Path(path_str).read_text(encoding="utf-8"))
        payloads[str(payload["sample_id"])] = payload
    return payloads


def read_lengths_total(path_str: str) -> int:
    path = pathlib.Path(path_str)
    opener = gzip.open if path.suffix == ".gz" else open
    total = 0
    with opener(path, "rt", encoding="utf-8") as handle:
        for idx, line in enumerate(handle):
            if idx % 4 == 1:
                total += len(line.rstrip("\n"))
    return total


def retained_bases_by_sample(
    runtime_root: str,
    clean_reads_dir: str,
    stage_label: str,
) -> dict[str, int]:
    base_dir = resolve_runtime_path(runtime_root, clean_reads_dir) / stage_label
    counts: dict[str, int] = {}
    for read1_path in sorted(base_dir.glob(f"*.{stage_label}.nonhost.R1.fastq.gz")):
        sample_id = read1_path.name.replace(f".{stage_label}.nonhost.R1.fastq.gz", "")
        read2_path = base_dir / f"{sample_id}.{stage_label}.nonhost.R2.fastq.gz"
        counts[sample_id] = read_lengths_total(str(read1_path)) + read_lengths_total(
            str(read2_path)
        )
    return counts


def write_accounting_tsv(
    accounting_tsv: str,
    fastp_jsons: list[str],
    rat_counts_jsons: list[str],
    human_counts_jsons: list[str],
) -> None:
    trimmed_summary = trimmed_summary_by_sample(fastp_jsons)
    rat_counts = stage_counts_by_sample(rat_counts_jsons)
    human_counts = stage_counts_by_sample(human_counts_jsons)

    sample_ids = sorted(trimmed_summary)
    with pathlib.Path(accounting_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Trimmed pairs",
                "Removed pairs: rat",
                "Removed pairs: rat (% of all)",
                "Rat-depleted pairs",
                "Removed pairs: human",
                "Removed pairs: human (% of rat-depleted)",
                "Final retained pairs",
                "Final retained pairs (% of all)",
            ]
        )
        for sample_id in sample_ids:
            rat = rat_counts[sample_id]
            human = human_counts[sample_id]
            trimmed = trimmed_summary[sample_id]["pairs"]
            writer.writerow(
                [
                    sample_id,
                    trimmed,
                    rat["removed_pairs"],
                    f"{float(rat['removed_pct']):.2f}",
                    rat["retained_pairs"],
                    human["removed_pairs"],
                    f"{float(human['removed_pct']):.2f}",
                    human["retained_pairs"],
                    f"{(100.0 * int(human['retained_pairs']) / trimmed) if trimmed else 0.0:.2f}",
                ]
            )


def write_nucleotide_accounting_tsv(
    nucleotide_accounting_tsv: str,
    fastp_jsons: list[str],
    runtime_root: str,
    clean_reads_dir: str,
) -> None:
    trimmed_summary = trimmed_summary_by_sample(fastp_jsons)
    rat_retained_bases = retained_bases_by_sample(runtime_root, clean_reads_dir, "rat")
    human_retained_bases = retained_bases_by_sample(
        runtime_root, clean_reads_dir, "human"
    )

    sample_ids = sorted(trimmed_summary)
    with pathlib.Path(nucleotide_accounting_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Trimmed nucleotides",
                "Removed nucleotides: rat",
                "Removed nucleotides: rat (% of all)",
                "Rat-depleted nucleotides",
                "Removed nucleotides: human",
                "Removed nucleotides: human (% of rat-depleted)",
                "Final retained nucleotides",
                "Final retained nucleotides (% of all)",
            ]
        )
        for sample_id in sample_ids:
            trimmed_bases = trimmed_summary[sample_id]["bases"]
            rat_bases = rat_retained_bases[sample_id]
            human_bases = human_retained_bases[sample_id]
            rat_removed_bases = trimmed_bases - rat_bases
            human_removed_bases = rat_bases - human_bases
            writer.writerow(
                [
                    sample_id,
                    trimmed_bases,
                    rat_removed_bases,
                    f"{(100.0 * rat_removed_bases / trimmed_bases) if trimmed_bases else 0.0:.2f}",
                    rat_bases,
                    human_removed_bases,
                    f"{(100.0 * human_removed_bases / rat_bases) if rat_bases else 0.0:.2f}",
                    human_bases,
                    f"{(100.0 * human_bases / trimmed_bases) if trimmed_bases else 0.0:.2f}",
                ]
            )


def parse_conda_versions(env_yml: str, package_names: list[str]) -> dict[str, str]:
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
        key = package_name.strip().lower()
        if key in wanted:
            versions[wanted[key]] = package_version.strip()
    return versions


def manifest_rows(reference_manifest: str) -> list[dict[str, str]]:
    with pathlib.Path(reference_manifest).open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def staged_paths(pattern: str) -> list[str]:
    return sorted(
        str(path)
        for path in pathlib.Path(".").glob(pattern)
        if path.is_file()
    )


def write_software_versions_tsv(
    software_versions_tsv: str,
    host_depletion_env_yml: str,
    reference_manifest: str,
    rat_reference_id: str,
    human_reference_id: str,
) -> None:
    package_versions = parse_conda_versions(
        host_depletion_env_yml,
        ["bwa", "samtools", "multiqc", "python"],
    )
    display_names = {
        "bwa": "BWA",
        "multiqc": "MultiQC",
        "python": "Python",
        "samtools": "SAMtools",
    }
    descriptions = {
        "bwa": "Short-read host mapping for depletion.",
        "multiqc": "Aggregation of host-depletion outputs into one report.",
        "python": "Runtime used inside the host-depletion analysis environment.",
        "samtools": "Alignment processing, filtering, and FASTQ recovery.",
    }

    selected_rows = {
        row["reference_id"]: row
        for row in manifest_rows(reference_manifest)
        if row["reference_id"] in {rat_reference_id, human_reference_id}
    }

    rows: list[list[str]] = [
        [
            "db_ncbi_assembly",
            "database",
            "NCBI Assembly",
            "accession-resolved retrieval",
            "Reference assemblies are retrieved by accession from NCBI Assembly.",
        ]
    ]

    for package_name in sorted(package_versions):
        rows.append(
            [
                f"software_{package_name}",
                "software",
                display_names[package_name],
                package_versions[package_name],
                descriptions[package_name],
            ]
        )

    for reference_id in sorted(selected_rows):
        row = selected_rows[reference_id]
        rows.append(
            [
                "ref_seq_human" if reference_id == human_reference_id else "ref_seq_rat",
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


def prepare_host_depletion_multiqc_inputs(
    methods_md: str,
    diagram_svg: str,
    reference_manifest: str,
    runtime_root: str,
    report_path: str,
    bam_dir: str,
    clean_reads_dir: str,
    metrics_dir: str,
    host_depletion_env_yml: str,
    rat_reference_id: str,
    human_reference_id: str,
    methods_html: str,
    diagram_html: str,
    locations_tsv: str,
    accounting_tsv: str,
    nucleotide_accounting_tsv: str,
    software_versions_tsv: str,
) -> int:
    fastp_jsons = staged_paths("*.fastp.json")
    rat_counts_jsons = staged_paths("*.rat.counts.json")
    human_counts_jsons = staged_paths("*.human.counts.json")

    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(diagram_svg, diagram_html)
    write_locations_tsv(
        locations_tsv=locations_tsv,
        report_path=report_path,
        bam_dir=bam_dir,
        clean_reads_dir=clean_reads_dir,
        metrics_dir=metrics_dir,
    )
    write_accounting_tsv(
        accounting_tsv=accounting_tsv,
        fastp_jsons=fastp_jsons,
        rat_counts_jsons=rat_counts_jsons,
        human_counts_jsons=human_counts_jsons,
    )
    write_nucleotide_accounting_tsv(
        nucleotide_accounting_tsv=nucleotide_accounting_tsv,
        fastp_jsons=fastp_jsons,
        runtime_root=runtime_root,
        clean_reads_dir=clean_reads_dir,
    )
    write_software_versions_tsv(
        software_versions_tsv=software_versions_tsv,
        host_depletion_env_yml=host_depletion_env_yml,
        reference_manifest=reference_manifest,
        rat_reference_id=rat_reference_id,
        human_reference_id=human_reference_id,
    )
    logger.info(f"Wrote methods HTML to `{methods_html}`.")
    logger.info(f"Wrote pipeline diagram HTML to `{diagram_html}`.")
    logger.info(f"Wrote output locations TSV to `{locations_tsv}`.")
    logger.info(f"Wrote accounting TSV to `{accounting_tsv}`.")
    logger.info(
        f"Wrote nucleotide accounting TSV to `{nucleotide_accounting_tsv}`."
    )
    logger.info(f"Wrote software versions TSV to `{software_versions_tsv}`.")
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    diagram_svg = str(arguments["<diagram_svg>"])
    reference_manifest = str(arguments["<reference_manifest>"])
    runtime_root = str(arguments["<runtime_root>"])
    report_path = str(arguments["<report_path>"])
    bam_dir = str(arguments["<bam_dir>"])
    clean_reads_dir = str(arguments["<clean_reads_dir>"])
    metrics_dir = str(arguments["<metrics_dir>"])
    host_depletion_env_yml = str(arguments["<host_depletion_env_yml>"])
    rat_reference_id = str(arguments["<rat_reference_id>"])
    human_reference_id = str(arguments["<human_reference_id>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    locations_tsv = require_option(arguments["--locations-tsv"], "--locations-tsv")
    accounting_tsv = require_option(arguments["--accounting-tsv"], "--accounting-tsv")
    nucleotide_accounting_tsv = require_option(
        arguments["--nucleotide-accounting-tsv"],
        "--nucleotide-accounting-tsv",
    )
    software_versions_tsv = require_option(
        arguments["--software-versions-tsv"],
        "--software-versions-tsv",
    )

    sys.exit(
        prepare_host_depletion_multiqc_inputs(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            reference_manifest=reference_manifest,
            runtime_root=runtime_root,
            report_path=report_path,
            bam_dir=bam_dir,
            clean_reads_dir=clean_reads_dir,
            metrics_dir=metrics_dir,
            host_depletion_env_yml=host_depletion_env_yml,
            rat_reference_id=rat_reference_id,
            human_reference_id=human_reference_id,
            methods_html=methods_html,
            diagram_html=diagram_html,
            locations_tsv=locations_tsv,
            accounting_tsv=accounting_tsv,
            nucleotide_accounting_tsv=nucleotide_accounting_tsv,
            software_versions_tsv=software_versions_tsv,
        )
    )
