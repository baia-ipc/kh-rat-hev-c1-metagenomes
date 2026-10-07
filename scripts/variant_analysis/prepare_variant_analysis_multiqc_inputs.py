#!/usr/bin/env python3
"""
Prepare MultiQC input files for the variant-analysis workflow.

Usage:
    prepare_variant_analysis_multiqc_inputs.py [options] <methods_md> <diagram_svg> <env_yml> [<vs_c1_tsv>...]

Arguments:
    <methods_md>    Methods paragraph file for the workflow.
    <diagram_svg>   SVG diagram to embed into the report.
    <env_yml>       Conda environment file used for the workflow.
    <vs_c1_tsv>...  Per-accession cohort-shared comparison tables
                    (shared_across_all_samples_vs_<accession>.tsv); pivoted into
                    one matrix with a status column per comparator genome.

Options:
    --methods-html PATH             Write the HTML methods section to PATH (required).
    --diagram-html PATH             Write the HTML diagram section to PATH (required).
    --software-versions-tsv PATH    Write the versions TSV to PATH (required).
    --variants-tsv PATH             Combined ORF substitution table (from aggregate_orf_variants.py).
    --variants-out PATH             Write the MultiQC-ready variants table to PATH.
    --indels-tsv PATH               Combined ORF indel table (from aggregate_orf_variants.py).
    --indels-out PATH               Write the MultiQC-ready indels table to PATH.
    --summary-tsv PATH              Per-sample x per-ORF summary table (from summarize_orf_variants.py).
    --summary-out PATH              Write the MultiQC-ready summary table to PATH.
    --c1-summary-tsv PATH           Per-sample x per-ORF C1-comparison counts table
                                    (from summarize_c1_comparison_counts.py).
    --c1-summary-out PATH           Write the MultiQC-ready C1-comparison counts table to PATH.
    --unshared-tsv PATH             Per-sample x per-ORF unshared-variant labels table
                                    (from summarize_novel_c1_variants.py).
    --unshared-out PATH             Write the MultiQC-ready unshared-variant table to PATH.
    --shared-tsv PATH               Cohort-shared variant table (from find_shared_variants.py).
    --shared-out PATH               Write the MultiQC-ready cohort-shared table to PATH.
    --shared-summary-tsv PATH       Cohort-shared summary by gene (from find_shared_variants.py).
    --shared-summary-out PATH       Write the MultiQC-ready cohort-shared summary to PATH.
    --c1-per-reference-tsv PATH     Per-comparator counts for the cohort-shared vs C1a comparison
                                    (from compare_shared_variants_to_c1_references.py).
    --c1-per-reference-out PATH     Write the MultiQC-ready per-comparator table to PATH.
    --vs-c1-matrix-out PATH         Write the pivoted per-accession status matrix to PATH.
    --shared-aa-tsv PATH            Long per-comparator amino-acid table
                                    (from compare_shared_aa_to_c1_references.py).
    --shared-aa-out PATH            Write the pivoted amino-acid matrix to PATH.
    -v --verbose                    Enable verbose logging.
    -q --quiet                      Suppress log output.
    -V --version                    Show the script version and exit.
    -h --help                       Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def write_methods_html(methods_md: Path, methods_html: Path) -> None:
    methods_text = methods_md.read_text(encoding="utf-8").strip()
    html = "\n".join([
        "<!--",
        "id: methods_summary",
        'section_name: "Methods summary"',
        'description: "Variant analysis methods: reference alignment, ORF substitution and indel calling"',
        "-->",
        methods_text,
        "",
    ])
    methods_html.write_text(html, encoding="utf-8")


def read_svg_markup(diagram_svg: Path) -> str:
    svg_text = diagram_svg.read_text(encoding="utf-8").strip()
    if svg_text.startswith("<?xml"):
        svg_text = svg_text.split("?>", 1)[1].lstrip()
    return svg_text


def write_diagram_html(diagram_svg: Path, diagram_html: Path) -> None:
    # Embedded as raw inline <svg> markup (matching how
    # phylogenetic_analysis's own workflow diagram is embedded) rather than
    # an <img src="..."> reference: MultiQC's custom-content HTML sections
    # render literal markup placed in the page, but do not resolve a
    # relative-path <img src> to the staged file next to the report.
    svg_markup = read_svg_markup(diagram_svg)
    html = "\n".join([
        "<!--",
        "id: pipeline_diagram",
        'section_name: "Pipeline diagram"',
        'description: "Workflow diagram showing variant-analysis stages"',
        "-->",
        '<div style="max-width: 1200px; margin: 0 auto;">',
        svg_markup,
        "</div>",
        "",
    ])
    diagram_html.write_text(html, encoding="utf-8")


def write_software_versions_tsv(env_yml: Path, software_versions_tsv: Path) -> None:
    rows: list[tuple[str, str]] = []
    for raw_line in env_yml.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line.startswith("- "):
            continue
        dependency = line[2:].strip()
        if not dependency or "=" not in dependency:
            continue
        name, version = dependency.split("=", 1)
        rows.append((name.strip(), version.strip()))

    with software_versions_tsv.open("w", encoding="utf-8", newline="\n") as out:
        out.write("Software\tVersion\n")
        for name, version in sorted(rows):
            out.write(f"{name}\t{version}\n")


def rewrite_with_key(src: Path, dest: Path, build_key, drop_cols: tuple[str, ...] = ()) -> None:
    # MultiQC's custom-content table module needs a unique value in the
    # first column to key each row by; without one it collapses the whole
    # file into what it treats as a single sample's worth of data. None of
    # our tables have a naturally unique first column (a run/sample pair
    # repeats across many rows), so a synthesized "Sample" key is prepended
    # here, matching the same convention HPV's own
    # prepare_variant_multiqc_inputs.py uses for its equivalent tables.
    with src.open("r", encoding="utf-8", newline="") as inp, \
         dest.open("w", encoding="utf-8", newline="") as out:
        reader = csv.reader(inp, delimiter="\t")
        writer = csv.writer(out, delimiter="\t")
        # Some tables carry a leading "#" provenance comment and a blank line
        # before the real header (find_shared_variants.py writes one), so the
        # first meaningful row is sought rather than assumed.
        header = next(reader, None)
        while header is not None and (not any(header) or header[0].startswith("#")):
            header = next(reader, None)
        if header is None:
            return
        col = {name: idx for idx, name in enumerate(header)}
        # A column already carried verbatim by the synthesized key would
        # otherwise appear twice, so it is dropped from the body.
        keep = [i for i, name in enumerate(header) if name not in drop_cols]
        writer.writerow(["Sample"] + [header[i] for i in keep])
        for row in reader:
            if not row:
                continue
            writer.writerow([build_key(row, col)] + [row[i] for i in keep])


def variants_key(row: list[str], col: dict[str, int]) -> str:
    sample, gene, pos = row[col["sample"]], row[col["gene"]], row[col["pos"]]
    ref, alt = row[col["ref"]], row[col["alt"]]
    return f"{sample}:{gene}:{pos}:{ref}>{alt}"


def indels_key(row: list[str], col: dict[str, int]) -> str:
    sample, gene = row[col["sample"]], row[col["gene"]]
    indel_type, ref_pos = row[col["type"]], row[col["ref_pos"]]
    return f"{sample}:{gene}:{indel_type}:{ref_pos}"


def shared_key(row: list[str], col: dict[str, int]) -> str:
    gene, pos = row[col["gene"]], row[col["pos"]]
    ref, alt = row[col["ref"]], row[col["alt"]]
    return f"{gene}:{pos}:{ref}>{alt}"


def gene_key(row: list[str], col: dict[str, int]) -> str:
    return row[col["gene"]]


def accession_key(row: list[str], col: dict[str, int]) -> str:
    return row[col["c1_reference_accession"]]


def write_vs_c1_matrix(sources: list[Path], dest: Path) -> None:
    """One row per cohort-shared variant, one status column per comparator.

    Each source table repeats the same variant rows and differs only in its
    three accession-suffixed columns, so stacking them would multiply the row
    count by the number of comparators. Pivoting keeps the table inside
    MultiQC's table-rendering limit and puts every comparator on one line.
    """
    base_cols = ["gene", "pos", "ref", "alt", "Consequence", "amino_acid_change"]
    variants: dict[str, list[str]] = {}
    order: list[str] = []
    status: dict[str, dict[str, str]] = {}
    accessions: list[str] = []
    for src in sorted(sources, key=lambda s: s.name):
        accession = src.stem.split("_vs_", 1)[-1]
        accessions.append(accession)
        with src.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                key = f"{row['gene']}:{row['pos']}:{row['ref']}>{row['alt']}"
                if key not in variants:
                    variants[key] = [row[c] for c in base_cols]
                    order.append(key)
                status.setdefault(key, {})[accession] = row.get(f"status_in_{accession}", "")
    with dest.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["Variant"] + base_cols + accessions)
        for key in order:
            writer.writerow([key] + variants[key] + [status[key].get(a, "") for a in accessions])


def write_shared_aa_matrix(src: Path, dest: Path) -> None:
    """One row per shared missense substitution, one residue column per comparator.

    The long form repeats each substitution once per comparator genome, which
    would put the table past MultiQC's table-rendering limit; pivoting keeps
    every comparator on one line next to the cohort residue it is compared to.
    """
    base_cols = ["gene", "genome_pos", "codon_number", "ref_aa", "cambodian_aa"]
    variants: dict[str, list[str]] = {}
    order: list[str] = []
    residues: dict[str, dict[str, str]] = {}
    accessions: list[str] = []
    with src.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = f"{row['gene']}:{row['genome_pos']}"
            if key not in variants:
                variants[key] = [row[c] for c in base_cols]
                order.append(key)
            accession = row["comparator"]
            if accession not in accessions:
                accessions.append(accession)
            residues.setdefault(key, {})[accession] = row["comparator_aa"]
    with dest.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["Substitution"] + base_cols + sorted(accessions))
        for key in order:
            writer.writerow([key] + variants[key]
                            + [residues[key].get(a, "") for a in sorted(accessions)])


def summary_key(row: list[str], col: dict[str, int]) -> str:
    return f"{row[col['sample']]}:{row[col['gene']]}"


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    methods_md = Path(args["<methods_md>"])
    diagram_svg = Path(args["<diagram_svg>"])
    env_yml = Path(args["<env_yml>"])

    write_methods_html(methods_md, Path(args["--methods-html"]))
    write_diagram_html(diagram_svg, Path(args["--diagram-html"]))
    write_software_versions_tsv(env_yml, Path(args["--software-versions-tsv"]))

    if args["--variants-tsv"]:
        rewrite_with_key(Path(args["--variants-tsv"]), Path(args["--variants-out"]), variants_key)
    if args["--indels-tsv"]:
        rewrite_with_key(Path(args["--indels-tsv"]), Path(args["--indels-out"]), indels_key)
    if args["--summary-tsv"]:
        rewrite_with_key(Path(args["--summary-tsv"]), Path(args["--summary-out"]), summary_key)
    if args["--c1-summary-tsv"]:
        rewrite_with_key(Path(args["--c1-summary-tsv"]), Path(args["--c1-summary-out"]), summary_key)
    if args["--unshared-tsv"]:
        rewrite_with_key(Path(args["--unshared-tsv"]), Path(args["--unshared-out"]), summary_key)
    if args["--shared-tsv"]:
        rewrite_with_key(Path(args["--shared-tsv"]), Path(args["--shared-out"]), shared_key)
    if args["--shared-summary-tsv"]:
        rewrite_with_key(Path(args["--shared-summary-tsv"]), Path(args["--shared-summary-out"]), gene_key)
    if args["--c1-per-reference-tsv"]:
        rewrite_with_key(Path(args["--c1-per-reference-tsv"]),
                         Path(args["--c1-per-reference-out"]), accession_key,
                         drop_cols=("c1_reference_accession",))
    if args["<vs_c1_tsv>"] and args["--vs-c1-matrix-out"]:
        write_vs_c1_matrix([Path(p) for p in args["<vs_c1_tsv>"]], Path(args["--vs-c1-matrix-out"]))
    if args["--shared-aa-tsv"]:
        write_shared_aa_matrix(Path(args["--shared-aa-tsv"]), Path(args["--shared-aa-out"]))

    logger.info("Wrote methods, diagram, software-versions, and table MultiQC inputs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
