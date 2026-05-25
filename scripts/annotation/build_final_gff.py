#!/usr/bin/env python3
"""
Build a final per-sample GFF3 from Liftoff + tBLASTn evidence.

Starts from the Liftoff GFF (already projected via syntenic chaining) and
appends features that Liftoff missed but tBLASTn found with sufficient subject
coverage and identity. Every feature carries:
- a `gene=` / `locus_tag=` from the reference annotation,
- a `note=ORFx` taken from the reference `note` qualifier,
- a `source=liftoff|tblastn` attribute encoding provenance,
- `coverage=` / `sequence_identity=` for Liftoff features (kept verbatim) or
  `subject_cov=` / `pct_identity=` for tBLASTn rescues.

Usage:
    build_final_gff.py [options]

Options:
    --sample LABEL              Sample identifier (required).
    --assembler LABEL           Assembler label (required).
    --liftoff-gff PATH          Liftoff GFF (required).
    --liftoff-summary PATH      Liftoff per-feature summary TSV (required).
    --tblastn-hits PATH         tBLASTn `-outfmt 6 ...` table (required).
    --tblastn-summary PATH      tBLASTn presence summary TSV (required).
    --reference-features PATH   Reference features TSV (required).
    --consensus-fasta PATH      Consensus FASTA (used to embed ##sequence-region).
    --output-gff PATH           Output final GFF (required).
    --tblastn-min-cov FLOAT     Subject coverage required to rescue a feature [default: 0.30].
    --tblastn-min-identity FLOAT Identity (%) required to rescue [default: 50.0].
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import sys

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"

BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def require_option(value: str | None, option_name: str) -> str:
    if value is None or value == "":
        raise SystemExit(f"Missing required option `{option_name}`.")
    return value


def escape_gff(value: str) -> str:
    return (
        value.replace("%", "%25")
        .replace(";", "%3B")
        .replace("=", "%3D")
        .replace(",", "%2C")
        .replace("\t", "%09")
        .replace("\n", "%0A")
    )


def parse_attrs(attr_field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for chunk in attr_field.split(";"):
        chunk = chunk.strip()
        if not chunk or "=" not in chunk:
            continue
        key, value = chunk.split("=", 1)
        attrs[key.strip()] = value.strip()
    return attrs


def read_reference_features(path: pathlib.Path) -> dict[str, dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        out: dict[str, dict[str, str]] = {}
        for row in reader:
            gene = (row.get("gene_name") or "").strip()
            if gene:
                out[gene] = dict(row)
    return out


def read_fasta_lengths(path: pathlib.Path) -> dict[str, int]:
    sequences: dict[str, int] = {}
    if not path.exists():
        return sequences
    current = None
    length = 0
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    sequences[current] = length
                current = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
    if current is not None:
        sequences[current] = length
    return sequences


def read_blast(path: pathlib.Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    if not path.exists() or path.stat().st_size == 0:
        return rows
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < len(BLAST_COLUMNS):
                fields += [""] * (len(BLAST_COLUMNS) - len(fields))
            rows.append(dict(zip(BLAST_COLUMNS, fields)))
    return rows


def best_blast_hit(hsps: list[dict[str, str]]) -> dict[str, str] | None:
    if not hsps:
        return None
    return max(
        hsps,
        key=lambda row: (
            -float(row.get("evalue") or "inf"),
            float(row.get("bitscore") or 0),
        ),
    )


def parse_liftoff_gff(path: pathlib.Path) -> tuple[list[str], set[str]]:
    """Return (line list, set of reference gene names already present)."""
    lines: list[str] = []
    present: set[str] = set()
    if not path.exists() or path.stat().st_size == 0:
        return lines, present
    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line:
                continue
            lines.append(line)
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            if fields[2] not in {"gene", "mRNA", "CDS", "transcript"}:
                continue
            attrs = parse_attrs(fields[8])
            gene = attrs.get("gene") or attrs.get("Name") or attrs.get("locus_tag")
            if gene:
                present.add(gene)
    return lines, present


def matrix_final_source(liftoff_status: str, tblastn_status: str) -> str:
    """Mirror the precedence logic in build_coordinate_presence_table.detail_cell.

    Returns one of 'liftoff', 'tblastn', or 'absent'.
    """
    if liftoff_status == "full":
        return "liftoff"
    if tblastn_status == "full":
        return "tblastn"
    if liftoff_status == "partial":
        return "liftoff"
    if tblastn_status == "partial":
        return "tblastn"
    return "absent"


def matrix_completeness(liftoff_status: str, tblastn_status: str) -> str:
    """Return 'full' | 'partial' | 'absent' for the matrix's headline call."""
    if liftoff_status == "full" or tblastn_status == "full":
        return "full"
    if liftoff_status == "partial" or tblastn_status == "partial":
        return "partial"
    return "absent"


def annotate_liftoff_lines(
    lines: list[str],
    reference_by_gene: dict[str, dict[str, str]],
    final_source_by_gene: dict[str, str],
    completeness_by_gene: dict[str, str],
) -> list[str]:
    """Annotate each lifted feature with reference note + matrix-determined source.

    Column 2 (the GFF "source" column) is set to 'tblastn' when the master matrix's
    final source for that gene is tBLASTn; otherwise it stays as Liftoff. The
    `source_evidence=` and `completeness=` attributes are appended for traceability.
    """
    annotated: list[str] = []
    for raw in lines:
        if raw.startswith("#") or not raw.strip():
            annotated.append(raw)
            continue
        fields = raw.split("\t")
        if len(fields) < 9:
            annotated.append(raw)
            continue
        attrs = parse_attrs(fields[8])
        gene = attrs.get("gene") or attrs.get("Name") or attrs.get("locus_tag") or ""
        ref = reference_by_gene.get(gene, {})
        if ref.get("orf_label") and "note" not in attrs:
            attrs["note"] = escape_gff(ref["orf_label"])

        final_source = final_source_by_gene.get(gene, "liftoff")
        if final_source == "tblastn":
            fields[1] = "tblastn"
            attrs["source_evidence"] = "tblastn (call upgraded from Liftoff partial)"
        else:
            attrs.setdefault("source_evidence", "liftoff")

        completeness = completeness_by_gene.get(gene, "")
        if completeness:
            attrs["completeness"] = completeness

        fields[8] = ";".join(f"{k}={v}" for k, v in attrs.items())
        annotated.append("\t".join(fields))
    return annotated


def emit_tblastn_features(
    sample_label: str,
    summary_rows: list[dict[str, str]],
    blast_rows: list[dict[str, str]],
    liftoff_present: set[str],
    reference_by_gene: dict[str, dict[str, str]],
    completeness_by_gene: dict[str, str],
    min_cov: float,
    min_identity: float,
) -> list[str]:
    """Build GFF lines for genes that were full/partial in tBLASTn but missing in Liftoff."""
    hits_by_gene: dict[str, list[dict[str, str]]] = {}
    for row in blast_rows:
        gene = row["qseqid"].strip().split()[0]
        if gene:
            hits_by_gene.setdefault(gene, []).append(row)

    output_lines: list[str] = []
    counter = 1
    for row in summary_rows:
        gene = (row.get("gene_name") or "").strip()
        status = (row.get("status") or "").strip()
        if not gene or status == "absent":
            continue
        if gene in liftoff_present:
            continue
        try:
            cov = float(row.get("subject_cov_fraction") or 0.0)
            pident = float(row.get("best_pct_identity") or 0.0)
        except ValueError:
            continue
        if cov < min_cov or pident < min_identity:
            continue
        contig = (row.get("best_contig") or "").strip()
        best = best_blast_hit(hits_by_gene.get(gene, []))
        if not contig or not best:
            continue
        try:
            sstart = int(best["sstart"])
            send = int(best["send"])
        except ValueError:
            continue
        start = min(sstart, send)
        end = max(sstart, send)
        strand = "+" if sstart <= send else "-"
        ref = reference_by_gene.get(gene, {})
        orf = ref.get("orf_label", "")
        locus_tag = gene
        product = ref.get("product", "")
        cds_id = f"cds-{locus_tag}_tblastn_{counter}"
        gene_id = f"gene-{locus_tag}_tblastn_{counter}"
        counter += 1
        note_attr = f";note={escape_gff(orf)}" if orf else ""
        product_attr = f";product={escape_gff(product)}" if product else ""
        completeness = completeness_by_gene.get(gene, "")
        completeness_attr = f";completeness={completeness}" if completeness else ""
        shared_attrs = (
            f"Name={escape_gff(gene)};gene={escape_gff(gene)};"
            f"locus_tag={escape_gff(locus_tag)}{note_attr}"
            f";source_evidence=tblastn;subject_cov={cov:.3f}"
            f";pct_identity={pident:.2f}{completeness_attr}"
        )
        output_lines.append(
            "\t".join(
                [
                    contig,
                    "tblastn",
                    "gene",
                    str(start),
                    str(end),
                    ".",
                    strand,
                    ".",
                    f"ID={gene_id};{shared_attrs}",
                ]
            )
        )
        output_lines.append(
            "\t".join(
                [
                    contig,
                    "tblastn",
                    "CDS",
                    str(start),
                    str(end),
                    ".",
                    strand,
                    "0",
                    f"ID={cds_id};Parent={gene_id};{shared_attrs}{product_attr}",
                ]
            )
        )
    return output_lines


def read_summary(path: pathlib.Path) -> list[dict[str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(row) for row in reader]


def status_by_gene(summary_rows: list[dict[str, str]]) -> dict[str, str]:
    out: dict[str, str] = {}
    for row in summary_rows:
        gene = (row.get("gene_name") or "").strip()
        status = (row.get("status") or "absent").strip() or "absent"
        if gene:
            out[gene] = status
    return out


def build_final_gff(
    sample: str,
    assembler: str,
    liftoff_gff: str,
    liftoff_summary: str,
    tblastn_hits: str,
    tblastn_summary: str,
    reference_features: str,
    consensus_fasta: str | None,
    output_gff: str,
    tblastn_min_cov: float,
    tblastn_min_identity: float,
) -> int:
    reference_by_gene = read_reference_features(pathlib.Path(reference_features))
    liftoff_lines, liftoff_present = parse_liftoff_gff(pathlib.Path(liftoff_gff))
    liftoff_status = status_by_gene(read_summary(pathlib.Path(liftoff_summary)))
    summary_rows = read_summary(pathlib.Path(tblastn_summary))
    tblastn_status = status_by_gene(summary_rows)
    final_source_by_gene = {
        gene: matrix_final_source(
            liftoff_status.get(gene, "absent"),
            tblastn_status.get(gene, "absent"),
        )
        for gene in reference_by_gene
    }
    completeness_by_gene = {
        gene: matrix_completeness(
            liftoff_status.get(gene, "absent"),
            tblastn_status.get(gene, "absent"),
        )
        for gene in reference_by_gene
    }
    annotated_liftoff = annotate_liftoff_lines(
        liftoff_lines, reference_by_gene, final_source_by_gene, completeness_by_gene
    )
    blast_rows = read_blast(pathlib.Path(tblastn_hits))

    sample_label = f"{sample}.{assembler}"
    tblastn_features = emit_tblastn_features(
        sample_label,
        summary_rows,
        blast_rows,
        liftoff_present,
        reference_by_gene,
        completeness_by_gene,
        tblastn_min_cov,
        tblastn_min_identity,
    )

    consensus_lengths = (
        read_fasta_lengths(pathlib.Path(consensus_fasta)) if consensus_fasta else {}
    )

    header: list[str] = [
        "##gff-version 3",
        f"# sample={sample_label}",
        f"# generated_by=hev-c1 annotation step (Liftoff + tBLASTn rescue)",
    ]
    for contig, length in consensus_lengths.items():
        header.append(f"##sequence-region {contig} 1 {length}")

    has_liftoff_header = any(
        line.startswith("##gff-version") for line in annotated_liftoff
    )
    body: list[str] = []
    for line in annotated_liftoff:
        if line.startswith("##gff-version"):
            continue
        if line.startswith("##sequence-region"):
            # Already added above when consensus FASTA was provided.
            if not consensus_lengths:
                body.append(line)
            continue
        body.append(line)

    if tblastn_features:
        body.append(f"# {len(tblastn_features)//2} feature(s) rescued from tBLASTn evidence")
        body.extend(tblastn_features)

    output_path = pathlib.Path(output_gff)
    output_path.write_text("\n".join(header + body) + "\n", encoding="utf-8")
    logger.info(
        "Wrote final GFF with {} Liftoff line(s) and {} rescued feature line(s).",
        len(annotated_liftoff),
        len(tblastn_features),
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    set_logger(bool(arguments["--verbose"]), bool(arguments["--quiet"]))
    sys.exit(
        build_final_gff(
            sample=require_option(arguments["--sample"], "--sample"),
            assembler=require_option(arguments["--assembler"], "--assembler"),
            liftoff_gff=require_option(arguments["--liftoff-gff"], "--liftoff-gff"),
            liftoff_summary=require_option(
                arguments["--liftoff-summary"], "--liftoff-summary"
            ),
            tblastn_hits=require_option(arguments["--tblastn-hits"], "--tblastn-hits"),
            tblastn_summary=require_option(
                arguments["--tblastn-summary"], "--tblastn-summary"
            ),
            reference_features=require_option(
                arguments["--reference-features"], "--reference-features"
            ),
            consensus_fasta=arguments["--consensus-fasta"],
            output_gff=require_option(arguments["--output-gff"], "--output-gff"),
            tblastn_min_cov=float(arguments["--tblastn-min-cov"] or 0.30),
            tblastn_min_identity=float(arguments["--tblastn-min-identity"] or 50.0),
        )
    )
