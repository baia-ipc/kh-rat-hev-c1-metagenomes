#!/usr/bin/env python3
"""
Build a presence/absence matrix of HEV-C1 reference features across consensi.

The reference feature list comes from `extract_reference_proteins.py`. Each
per-sample Prokka GFF is scanned for CDS lines; a reference feature is marked
`X` for a sample when at least one CDS in the sample's GFF has a matching gene
name (case-insensitive, after stripping whitespace and trailing punctuation).
Match candidates are taken from the `gene=`, `Name=`, and `product=` GFF
attribute keys, in that order.

Usage:
    build_feature_presence_table.py [options] <gff>...

Arguments:
    <gff>  One or more Prokka GFF files (positional, repeatable).

Options:
    --reference-features PATH     Reference features TSV (required).
    --presence-tsv PATH           Write the full presence TSV to PATH.
    --presence-multiqc-tsv PATH   Write the MultiQC-discoverable presence TSV to PATH.
    --per-sample-tsv PATH         Write the per-sample summary TSV to PATH.
    --per-sample-multiqc-tsv PATH Write the MultiQC-discoverable per-sample TSV.
    --match-mode MODE             Match mode: `gene_name` [default: gene_name].
    -v --verbose                  Enable verbose logging.
    -q --quiet                    Suppress log output.
    -V --version                  Show the script version and exit.
    -h --help                     Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import string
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


def normalise_label(label: str) -> str:
    cleaned = label.strip().strip(string.punctuation + " ")
    return cleaned.casefold()


def parse_gff_attributes(attr_field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for chunk in attr_field.split(";"):
        chunk = chunk.strip()
        if not chunk or "=" not in chunk:
            continue
        key, value = chunk.split("=", 1)
        attrs[key.strip()] = value.strip()
    return attrs


def gff_candidate_labels(attrs: dict[str, str]) -> list[str]:
    candidates: list[str] = []
    for key in ("gene", "Name", "product"):
        value = attrs.get(key)
        if value:
            candidates.append(value)
    inference = attrs.get("inference", "")
    if inference:
        for chunk in inference.split(","):
            chunk = chunk.strip()
            marker = "similar to AA sequence:"
            if chunk.startswith(marker):
                trailing = chunk[len(marker):]
                if ":" in trailing:
                    candidates.append(trailing.rsplit(":", 1)[-1].strip())
                else:
                    candidates.append(trailing.strip())
    return candidates


def sample_label_from_path(gff_path: pathlib.Path) -> str:
    return gff_path.stem


def sample_id_and_assembler(label: str) -> tuple[str, str]:
    if "." in label:
        sample_id, _, assembler = label.rpartition(".")
        return sample_id, assembler
    return label, ""


def read_reference_features(path: str) -> list[dict[str, str]]:
    with pathlib.Path(path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader)


def ordered_reference_genes(rows: list[dict[str, str]]) -> list[str]:
    genes: list[str] = []
    seen: set[str] = set()
    for row in rows:
        gene = row.get("gene_name", "").strip()
        if not gene:
            continue
        key = normalise_label(gene)
        if key in seen:
            continue
        seen.add(key)
        genes.append(gene)
    return genes


def scan_gff(gff_path: pathlib.Path) -> tuple[set[str], int, int, set[str]]:
    """Return (matched normalised labels, total CDS, total contigs, raw labels)."""
    matched_norm: set[str] = set()
    raw_labels: set[str] = set()
    contigs: set[str] = set()
    total_cds = 0
    if not gff_path.exists() or gff_path.stat().st_size == 0:
        logger.warning("GFF `{}` is missing or empty.", gff_path)
        return matched_norm, total_cds, 0, raw_labels
    with gff_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            if fields[2] != "CDS":
                continue
            total_cds += 1
            contigs.add(fields[0])
            attrs = parse_gff_attributes(fields[8])
            for label in gff_candidate_labels(attrs):
                norm = normalise_label(label)
                if norm:
                    matched_norm.add(norm)
                    raw_labels.add(label.strip())
    return matched_norm, total_cds, len(contigs), raw_labels


def build_feature_presence_table(
    reference_features: str,
    gff_paths: list[str],
    presence_tsv: str,
    presence_multiqc_tsv: str,
    per_sample_tsv: str,
    per_sample_multiqc_tsv: str,
    match_mode: str,
) -> int:
    if match_mode not in {"gene_name"}:
        raise SystemExit(f"Unsupported match mode `{match_mode}`.")

    feature_rows = read_reference_features(reference_features)
    reference_genes = ordered_reference_genes(feature_rows)
    reference_norms = [normalise_label(g) for g in reference_genes]
    reference_norm_to_display = dict(zip(reference_norms, reference_genes))
    reference_set = set(reference_norms)

    samples: list[dict[str, object]] = []
    for raw_path in sorted(gff_paths):
        gff_path = pathlib.Path(raw_path)
        label = sample_label_from_path(gff_path)
        sample_id, assembler = sample_id_and_assembler(label)
        matched_norm, total_cds, contig_count, raw_labels = scan_gff(gff_path)
        matched_ref = sorted(matched_norm & reference_set)
        missing_ref = [
            reference_norm_to_display[norm]
            for norm in reference_norms
            if norm not in matched_norm
        ]
        extra_cds_labels = sorted(
            label
            for label in raw_labels
            if normalise_label(label) not in reference_set
        )
        samples.append(
            {
                "label": label,
                "sample_id": sample_id,
                "assembler": assembler,
                "total_cds": total_cds,
                "contigs": contig_count,
                "matched_norm": matched_norm,
                "matched_ref_norms": matched_ref,
                "missing_ref_display": missing_ref,
                "extra_cds_labels": extra_cds_labels,
            }
        )

    samples.sort(key=lambda row: (row["sample_id"], row["assembler"]))

    # --- presence matrix ---
    header = ["Sample"] + reference_genes
    presence_rows: list[list[str]] = []
    for sample in samples:
        cells = ["X" if norm in sample["matched_norm"] else "" for norm in reference_norms]
        presence_rows.append([sample["label"]] + cells)

    for path in (presence_tsv, presence_multiqc_tsv):
        with pathlib.Path(path).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(presence_rows)

    # --- per-sample summary ---
    per_sample_header = [
        "Sample",
        "Sample ID",
        "Assembler",
        "Contigs annotated",
        "Total CDS",
        "Matched HEV-C1 features",
        "Missing HEV-C1 features",
        "Extra (non-HEV-C1) CDS",
    ]
    per_sample_rows: list[list[str]] = []
    for sample in samples:
        per_sample_rows.append(
            [
                str(sample["label"]),
                str(sample["sample_id"]),
                str(sample["assembler"]),
                str(sample["contigs"]),
                str(sample["total_cds"]),
                str(len(sample["matched_ref_norms"])),
                "; ".join(sample["missing_ref_display"]),
                str(len(sample["extra_cds_labels"])),
            ]
        )

    for path in (per_sample_tsv, per_sample_multiqc_tsv):
        with pathlib.Path(path).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(per_sample_header)
            writer.writerows(per_sample_rows)

    logger.info(
        "Wrote presence matrix with {} sample(s) and {} reference feature(s).",
        len(samples),
        len(reference_genes),
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sys.exit(
        build_feature_presence_table(
            reference_features=require_option(
                arguments["--reference-features"], "--reference-features"
            ),
            gff_paths=[str(p) for p in arguments["<gff>"]],
            presence_tsv=require_option(arguments["--presence-tsv"], "--presence-tsv"),
            presence_multiqc_tsv=require_option(
                arguments["--presence-multiqc-tsv"], "--presence-multiqc-tsv"
            ),
            per_sample_tsv=require_option(
                arguments["--per-sample-tsv"], "--per-sample-tsv"
            ),
            per_sample_multiqc_tsv=require_option(
                arguments["--per-sample-multiqc-tsv"], "--per-sample-multiqc-tsv"
            ),
            match_mode=str(arguments["--match-mode"] or "gene_name"),
        )
    )
