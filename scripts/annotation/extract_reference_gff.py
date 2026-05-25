#!/usr/bin/env python3
"""
Convert a reference GenBank record into a GFF3 file usable by Liftoff.

Usage:
    extract_reference_gff.py [options] <genbank>

Arguments:
    <genbank>  Reference GenBank file (e.g. NC_038504.1.gb).

Options:
    --gff PATH             Write the GFF3 file to PATH.
    --include-mat-peptide  Emit mat_peptide features alongside CDS.
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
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


def strand_char(strand: int | None) -> str:
    if strand == 1:
        return "+"
    if strand == -1:
        return "-"
    return "."


def escape_gff(value: str) -> str:
    return (
        value.replace("%", "%25")
        .replace(";", "%3B")
        .replace("=", "%3D")
        .replace(",", "%2C")
        .replace("\t", "%09")
        .replace("\n", "%0A")
    )


def extract_reference_gff(
    genbank_path: str,
    gff_path: str,
    include_mat_peptide: bool,
) -> int:
    try:
        from Bio import SeqIO
    except ImportError as exc:
        raise SystemExit(
            "BioPython is required by extract_reference_gff.py; ensure the "
            "annotation conda environment is active."
        ) from exc

    keep_types = {"CDS"}
    if include_mat_peptide:
        keep_types.add("mat_peptide")

    lines: list[str] = ["##gff-version 3"]
    feature_count = 0
    for record in SeqIO.parse(genbank_path, "genbank"):
        seqid = record.id
        lines.append(f"##sequence-region {seqid} 1 {len(record.seq)}")
        gene_idx = 0
        for index, feature in enumerate(record.features):
            if feature.type not in keep_types:
                continue
            feature_count += 1
            gene_idx += 1
            gene = gene_label(feature, gene_idx)
            product = first_qualifier(feature, "product", gene) or gene
            locus_tag = first_qualifier(feature, "locus_tag", gene)
            orf_label = first_qualifier(feature, "note", "") or ""
            start = int(feature.location.start) + 1
            end = int(feature.location.end)
            strand = strand_char(feature.location.strand)
            gene_id = f"gene-{locus_tag}"
            cds_id = f"cds-{locus_tag}"
            note_attr = f";note={escape_gff(orf_label)}" if orf_label else ""
            shared_attrs = (
                f"ID={gene_id};Name={escape_gff(gene)};gene={escape_gff(gene)};"
                f"locus_tag={escape_gff(locus_tag)}{note_attr}"
            )
            lines.append(
                "\t".join(
                    [
                        seqid,
                        "GenBank",
                        "gene",
                        str(start),
                        str(end),
                        ".",
                        strand,
                        ".",
                        shared_attrs,
                    ]
                )
            )
            cds_attrs = (
                f"ID={cds_id};Parent={gene_id};Name={escape_gff(gene)};"
                f"gene={escape_gff(gene)};product={escape_gff(product)};"
                f"locus_tag={escape_gff(locus_tag)}{note_attr}"
            )
            lines.append(
                "\t".join(
                    [
                        seqid,
                        "GenBank",
                        feature.type,
                        str(start),
                        str(end),
                        ".",
                        strand,
                        "0",
                        cds_attrs,
                    ]
                )
            )

    if feature_count == 0:
        raise SystemExit(
            f"No CDS features found in `{genbank_path}`; cannot continue."
        )

    pathlib.Path(gff_path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("Wrote {} GFF feature(s) (parent gene + CDS pairs).", feature_count)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    set_logger(bool(arguments["--verbose"]), bool(arguments["--quiet"]))
    sys.exit(
        extract_reference_gff(
            genbank_path=str(arguments["<genbank>"]),
            gff_path=require_option(arguments["--gff"], "--gff"),
            include_mat_peptide=bool(arguments["--include-mat-peptide"]),
        )
    )
