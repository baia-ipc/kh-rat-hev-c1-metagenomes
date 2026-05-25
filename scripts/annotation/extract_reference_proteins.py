#!/usr/bin/env python3
"""
Extract proteins and feature metadata from a GenBank record.

The output protein FASTA is suitable for Prokka's `--proteins` flag: each header
starts with the gene/locus tag (so Prokka inherits it as the gene name) followed
by the product description, which Prokka uses as the `product` qualifier on
matching CDS in the annotated consensus.

Usage:
    extract_reference_proteins.py [options] <genbank>

Arguments:
    <genbank>  Reference GenBank file (e.g. NC_038504.1.gb).

Options:
    --proteins-faa PATH    Write the extracted protein FASTA to PATH.
    --features-tsv PATH    Write the feature metadata TSV to PATH.
    --include-mat-peptide  Include `mat_peptide` features alongside CDS.
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

import csv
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


def first_qualifier(feature, key: str, default: str | None = None) -> str | None:
    values = feature.qualifiers.get(key)
    if not values:
        return default
    return str(values[0]).strip() or default


def gene_label(feature, fallback_counter: int) -> str:
    for key in ("gene", "locus_tag", "label", "product"):
        value = first_qualifier(feature, key)
        if value:
            return value
    return f"feature_{fallback_counter}"


def feature_record_translation(feature, record) -> str:
    cached = first_qualifier(feature, "translation")
    if cached:
        return cached
    try:
        nucleotide = feature.extract(record.seq)
        protein = nucleotide.translate(table=1, to_stop=True)
        return str(protein)
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "Failed to translate feature `{}`: {}",
            first_qualifier(feature, "gene", "unknown"),
            exc,
        )
        return ""


def extract_reference_proteins(
    genbank_path: str,
    proteins_faa: str,
    features_tsv: str,
    include_mat_peptide: bool,
) -> int:
    try:
        from Bio import SeqIO
    except ImportError as exc:
        raise SystemExit(
            "BioPython is required by extract_reference_proteins.py; ensure the "
            "annotation conda environment is active."
        ) from exc

    keep_types = {"CDS"}
    if include_mat_peptide:
        keep_types.add("mat_peptide")

    feature_rows: list[dict[str, str]] = []
    fasta_records: list[str] = []

    record_iter = SeqIO.parse(genbank_path, "genbank")
    for record in record_iter:
        accession = record.id
        for index, feature in enumerate(record.features):
            if feature.type not in keep_types:
                continue
            gene = gene_label(feature, index + 1)
            product = first_qualifier(feature, "product", gene) or gene
            start = int(feature.location.start) + 1
            end = int(feature.location.end)
            strand_value = feature.location.strand
            if strand_value == 1:
                strand = "+"
            elif strand_value == -1:
                strand = "-"
            else:
                strand = "."
            protein = feature_record_translation(feature, record)
            feature_id = (
                first_qualifier(feature, "protein_id")
                or first_qualifier(feature, "locus_tag")
                or f"{gene}_{start}_{end}"
            )
            orf_label = first_qualifier(feature, "note", "") or ""
            feature_rows.append(
                {
                    "feature_id": feature_id,
                    "feature_type": feature.type,
                    "gene_name": gene,
                    "orf_label": orf_label,
                    "product": product,
                    "accession": accession,
                    "start": str(start),
                    "end": str(end),
                    "strand": strand,
                    "length_aa": str(len(protein)),
                }
            )
            if protein:
                header = f">{gene} {product} [accession={accession}]"
                fasta_records.append(header)
                for offset in range(0, len(protein), 60):
                    fasta_records.append(protein[offset : offset + 60])

    if not feature_rows:
        raise SystemExit(
            f"No CDS features found in `{genbank_path}`; cannot continue."
        )

    pathlib.Path(proteins_faa).write_text(
        "\n".join(fasta_records) + "\n", encoding="utf-8"
    )

    fieldnames = [
        "feature_id",
        "feature_type",
        "gene_name",
        "orf_label",
        "product",
        "accession",
        "start",
        "end",
        "strand",
        "length_aa",
    ]
    with pathlib.Path(features_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(feature_rows)

    logger.info(
        "Extracted {} feature(s) and {} protein record(s).",
        len(feature_rows),
        sum(1 for line in fasta_records if line.startswith(">")),
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sys.exit(
        extract_reference_proteins(
            genbank_path=str(arguments["<genbank>"]),
            proteins_faa=require_option(
                arguments["--proteins-faa"], "--proteins-faa"
            ),
            features_tsv=require_option(
                arguments["--features-tsv"], "--features-tsv"
            ),
            include_mat_peptide=bool(arguments["--include-mat-peptide"]),
        )
    )
