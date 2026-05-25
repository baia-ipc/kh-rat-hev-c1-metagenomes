#!/usr/bin/env python3
"""
Combine Liftoff, tBLASTn, and synteny signals into the coordinate-aware tables.

Per (sample, gene), the precedence is:
1. Liftoff `full` → `F` (source `liftoff`)
2. tBLASTn `full` → `F*t` (source `tblastn`)
3. Liftoff `partial` or tBLASTn `partial` (whichever is stronger) → `P` (suffix `*t` if tBLASTn-only)
4. Else `-`

Usage:
    build_coordinate_presence_table.py [options]

Options:
    --reference-features PATH          Reference features TSV (required).
    --liftoff-glob GLOB                Glob for per-sample Liftoff summaries [default: *.liftoff.summary.tsv].
    --tblastn-glob GLOB                Glob for per-sample tBLASTn summaries [default: *.tblastn.summary.tsv].
    --synteny-feature-glob GLOB        Glob for per-sample synteny feature TSVs [default: *.synteny.features.tsv].
    --synteny-sample-glob GLOB         Glob for per-sample synteny sample TSVs [default: *.synteny.sample.tsv].
    --presence-tsv PATH                Output master presence TSV.
    --presence-detail-tsv PATH         Output per-(sample, gene) detail TSV.
    --gene-order-tsv PATH              Output per-sample gene-order/structural TSV.
    --presence-multiqc-tsv PATH        MultiQC-staged copy of the presence matrix.
    --gene-order-multiqc-tsv PATH      MultiQC-staged copy of the gene-order table.
    -v --verbose                    Enable verbose logging.
    -q --quiet                      Suppress log output.
    -V --version                    Show the script version and exit.
    -h --help                       Show this help message and exit.
"""

from __future__ import annotations

import csv
import glob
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
    if value is None or value == "":
        raise SystemExit(f"Missing required option `{option_name}`.")
    return value


def read_reference_genes(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows: list[dict[str, str]] = []
        seen: set[str] = set()
        for row in reader:
            gene = (row.get("gene_name") or "").strip()
            if not gene or gene in seen:
                continue
            seen.add(gene)
            rows.append(
                {
                    "gene_name": gene,
                    "orf_label": (row.get("orf_label") or "").strip(),
                    "accession": (row.get("accession") or "").strip(),
                    "start": (row.get("start") or "").strip(),
                    "end": (row.get("end") or "").strip(),
                }
            )
    return rows


def reference_length_nt(entry: dict[str, str]) -> int:
    try:
        start = int(entry.get("start") or 0)
        end = int(entry.get("end") or 0)
    except ValueError:
        return 0
    if start <= 0 or end <= 0:
        return 0
    return abs(end - start) + 1


def reference_row_label(entries: list[dict[str, str]]) -> str:
    accessions = [entry.get("accession", "") for entry in entries if entry.get("accession")]
    accession = accessions[0] if accessions else ""
    return f"Reference ({accession})" if accession else "Reference"


def column_label(entry: dict[str, str]) -> str:
    gene = entry["gene_name"]
    orf = entry.get("orf_label", "")
    return f"{gene}/{orf}" if orf else gene


def gene_position(entry: dict[str, str]) -> int:
    try:
        return int(entry.get("start") or 0)
    except ValueError:
        return 0


def read_tsv_records(path: pathlib.Path) -> list[dict[str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(row) for row in reader]


def index_by_sample_gene(paths: list[str]) -> dict[tuple[str, str], dict[str, str]]:
    out: dict[tuple[str, str], dict[str, str]] = {}
    for path in paths:
        for record in read_tsv_records(pathlib.Path(path)):
            sample = record.get("Sample", "").strip()
            gene = record.get("gene_name", "").strip()
            if sample and gene:
                out[(sample, gene)] = record
    return out


def index_by_sample(paths: list[str]) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for path in paths:
        for record in read_tsv_records(pathlib.Path(path)):
            sample = record.get("Sample", "").strip()
            if sample:
                out[sample] = record
    return out


def feature_observed(
    sample: str,
    entry: dict[str, str],
    call_record: dict[str, object],
) -> dict[str, object] | None:
    """Return a record describing where a present feature lands on the consensus.

    Looks at Liftoff first (authoritative coords), then synteny, then tBLASTn.
    Returns None when the feature is absent from all sources.
    """
    cell = call_record.get("cell", "-")
    if cell == "-":
        return None
    gene = entry["gene_name"]
    orf = entry.get("orf_label", "")
    liftoff = call_record.get("liftoff") or {}
    synteny = call_record.get("synteny") or {}
    tblastn = call_record.get("tblastn") or {}

    contig: str = ""
    start: int = 0
    strand: str = "+"

    def to_int(value: object) -> int:
        try:
            return int(str(value))
        except (TypeError, ValueError):
            return 0

    if liftoff.get("status") in {"full", "partial"} and liftoff.get("target_contig"):
        contig = str(liftoff.get("target_contig"))
        start = to_int(liftoff.get("target_start"))
        strand_raw = str(liftoff.get("strand") or "+")
        strand = "+" if strand_raw in {"+", "."} else "-"
    elif synteny.get("call") in {"full", "partial"} and synteny.get("primary_contig"):
        contig = str(synteny.get("primary_contig"))
        start = to_int(synteny.get("projected_start"))
        strand = str(synteny.get("strand_vs_reference") or "+")
    elif tblastn.get("status") in {"full", "partial"} and tblastn.get("best_contig"):
        contig = str(tblastn.get("best_contig"))
        # tBLASTn summary has no consensus coordinate; sort by reference start so the
        # rescued feature still slots into the right order.
        start = to_int(entry.get("start"))
        strand = "+"
    else:
        return None

    return {
        "gene_name": gene,
        "orf_label": orf,
        "label": f"{gene}/{orf}" if orf else gene,
        "contig": contig,
        "start": start,
        "strand": strand,
    }


def derive_gene_order(
    sample: str,
    reference_entries: list[dict[str, str]],
    call_by_gene: dict[str, dict[str, object]],
    synteny_record: dict[str, str],
) -> tuple[str, str, int, list[str], list[str], str, str]:
    """Compute observed order + structural status from the final coordinate calls."""
    observed: list[dict[str, object]] = []
    absent_labels: list[str] = []
    for entry in reference_entries:
        gene = entry["gene_name"]
        call_record = call_by_gene.get(gene, {})
        feature = feature_observed(sample, entry, call_record)
        if feature is None:
            label = entry["gene_name"]
            orf = entry.get("orf_label", "")
            absent_labels.append(f"{label}/{orf}" if orf else label)
            continue
        observed.append(feature)

    # Sort observed features by contig then position to emit the "as seen on consensus" order.
    observed_sorted = sorted(observed, key=lambda f: (f["contig"], f["start"], f["gene_name"]))
    observed_str_tokens: list[str] = []
    for feature in observed_sorted:
        token = feature["label"]
        if feature["strand"] == "-":
            token = f"-{token}"
        observed_str_tokens.append(token)
    observed_str = ", ".join(observed_str_tokens)

    expected_present_labels = [
        feature["label"]
        for feature in sorted(
            observed,
            key=lambda f: (
                next(
                    (
                        i
                        for i, ref in enumerate(reference_entries)
                        if ref["gene_name"] == f["gene_name"]
                    ),
                    10**9,
                )
            ),
        )
    ]
    observed_labels_in_consensus_order = [feature["label"] for feature in observed_sorted]
    match_order = "yes" if observed_labels_in_consensus_order == expected_present_labels else "no"

    contigs = {feature["contig"] for feature in observed if feature["contig"]}
    contig_count = len(contigs)
    inversions = sorted({feature["label"] for feature in observed if feature["strand"] == "-"})
    translocations: list[str] = []
    if match_order == "no":
        translocations = [
            obs
            for obs, exp in zip(observed_labels_in_consensus_order, expected_present_labels)
            if obs != exp
        ] or observed_labels_in_consensus_order

    if absent_labels:
        status = "incomplete"
    elif contig_count > 1:
        status = "multi_contig"
    elif inversions and translocations:
        status = "rearranged"
    elif inversions:
        status = "inversion"
    elif translocations:
        status = "translocation"
    elif (synteny_record.get("Structural status") or "").strip() == "gap_only":
        status = "gap_only"
    else:
        status = "collinear"

    notes_parts: list[str] = []
    if absent_labels:
        notes_parts.append(f"absent: {', '.join(absent_labels)}")
    if inversions:
        notes_parts.append(f"reverse-strand on consensus: {', '.join(inversions)}")
    if contig_count > 1:
        notes_parts.append(f"features split across {contig_count} contigs")
    gap_runs = synteny_record.get("N-gap runs (>=10bp)", "0")
    try:
        if int(gap_runs) > 0:
            notes_parts.append(f"{gap_runs} N-gap run(s) ≥10 bp")
    except ValueError:
        pass
    notes = "; ".join(notes_parts)

    return observed_str, match_order, contig_count, inversions, translocations, status, notes


def _length_from_record(record: dict[str, str], start_key: str, end_key: str) -> int:
    try:
        start = int(record.get(start_key) or 0)
        end = int(record.get(end_key) or 0)
    except (TypeError, ValueError):
        return 0
    if start <= 0 or end <= 0:
        return 0
    return abs(end - start) + 1


def length_for_source(
    source: str,
    liftoff: dict[str, str] | None,
    tblastn: dict[str, str] | None,
) -> int:
    if source == "liftoff" and liftoff:
        return _length_from_record(liftoff, "target_start", "target_end")
    if source == "tblastn" and tblastn:
        span = (tblastn.get("consensus_span_nt") or "").strip()
        try:
            span_int = int(span)
            if span_int > 0:
                return span_int
        except ValueError:
            pass
        return _length_from_record(tblastn, "consensus_start", "consensus_end")
    return 0


def detail_cell(
    liftoff: dict[str, str] | None,
    tblastn: dict[str, str] | None,
    synteny: dict[str, str] | None,
) -> tuple[str, str, int]:
    """Return (matrix_cell_call, source_label, projected_length_nt)."""
    liftoff_status = (liftoff or {}).get("status", "absent")
    tblastn_status = (tblastn or {}).get("status", "absent")
    if liftoff_status == "full":
        return "F", "liftoff", length_for_source("liftoff", liftoff, tblastn)
    if tblastn_status == "full":
        return "F*t", "tblastn", length_for_source("tblastn", liftoff, tblastn)
    if liftoff_status == "partial":
        return "P", "liftoff", length_for_source("liftoff", liftoff, tblastn)
    if tblastn_status == "partial":
        return "P*t", "tblastn", length_for_source("tblastn", liftoff, tblastn)
    return "-", "absent", 0


def format_cell(call: str, length_nt: int) -> str:
    if call == "-" or length_nt <= 0:
        return call
    return f"{call} ({length_nt} nt)"


def build_coordinate_presence_table(
    reference_features: str,
    liftoff_paths: list[str],
    tblastn_paths: list[str],
    synteny_feature_paths: list[str],
    synteny_sample_paths: list[str],
    presence_tsv: str,
    presence_detail_tsv: str,
    gene_order_tsv: str,
    presence_multiqc_tsv: str,
    gene_order_multiqc_tsv: str,
) -> int:
    reference_entries = read_reference_genes(pathlib.Path(reference_features))
    if not reference_entries:
        raise SystemExit(
            f"Reference features TSV `{reference_features}` has no `gene_name` rows."
        )
    reference_genes = [entry["gene_name"] for entry in reference_entries]
    column_labels = [column_label(entry) for entry in reference_entries]
    orf_by_gene = {entry["gene_name"]: entry["orf_label"] for entry in reference_entries}
    position_by_gene = {
        entry["gene_name"]: gene_position(entry) for entry in reference_entries
    }

    liftoff_index = index_by_sample_gene(liftoff_paths)
    tblastn_index = index_by_sample_gene(tblastn_paths)
    synteny_feature_index = index_by_sample_gene(synteny_feature_paths)
    synteny_sample_index = index_by_sample(synteny_sample_paths)

    samples: list[str] = sorted(
        {
            key[0]
            for key in liftoff_index.keys()
            | tblastn_index.keys()
            | synteny_feature_index.keys()
        }
        | set(synteny_sample_index.keys())
    )

    matrix_header = ["Sample"] + column_labels
    reference_row = [reference_row_label(reference_entries)] + [
        f"{length} nt" if (length := reference_length_nt(entry)) else "-"
        for entry in reference_entries
    ]
    matrix_rows: list[list[str]] = [reference_row]
    detail_rows: list[list[str]] = []
    final_calls_per_sample: dict[str, dict[str, dict[str, object]]] = {}
    for sample in samples:
        row = [sample]
        per_gene: dict[str, dict[str, object]] = {}
        for gene in reference_genes:
            liftoff = liftoff_index.get((sample, gene))
            tblastn = tblastn_index.get((sample, gene))
            synteny = synteny_feature_index.get((sample, gene))
            cell, source, length_nt = detail_cell(liftoff, tblastn, synteny)
            row.append(format_cell(cell, length_nt))
            per_gene[gene] = {
                "cell": cell,
                "source": source,
                "length_nt": length_nt,
                "liftoff": liftoff or {},
                "tblastn": tblastn or {},
                "synteny": synteny or {},
            }
            detail_rows.append(
                [
                    sample,
                    gene,
                    orf_by_gene.get(gene, ""),
                    cell,
                    source,
                    str(length_nt) if length_nt else "",
                    (liftoff or {}).get("status", "absent"),
                    (liftoff or {}).get("coverage", ""),
                    (liftoff or {}).get("sequence_identity", ""),
                    (tblastn or {}).get("status", "absent"),
                    (tblastn or {}).get("subject_cov_fraction", ""),
                    (tblastn or {}).get("best_pct_identity", ""),
                    (synteny or {}).get("call", "absent"),
                    (synteny or {}).get("fraction_covered", ""),
                    (synteny or {}).get("primary_contig", ""),
                    (synteny or {}).get("strand_vs_reference", ""),
                ]
            )
        matrix_rows.append(row)
        final_calls_per_sample[sample] = per_gene

    detail_header = [
        "Sample",
        "gene_name",
        "orf_label",
        "final_call",
        "final_source",
        "projected_length_nt",
        "liftoff_status",
        "liftoff_coverage",
        "liftoff_sequence_identity",
        "tblastn_status",
        "tblastn_subject_cov",
        "tblastn_pct_identity",
        "synteny_call",
        "synteny_fraction_covered",
        "synteny_primary_contig",
        "synteny_strand_vs_reference",
    ]

    for path in (presence_tsv, presence_multiqc_tsv):
        with pathlib.Path(path).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(matrix_header)
            writer.writerows(matrix_rows)

    with pathlib.Path(presence_detail_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(detail_header)
        writer.writerows(detail_rows)

    gene_order_header = [
        "Sample",
        "Observed order",
        "Match reference order?",
        "Contigs spanning HEV",
        "Inversions",
        "Translocations",
        "Structural status",
        "N-gap runs (>=10bp)",
        "Notes",
    ]
    gene_order_rows: list[list[str]] = []
    for sample in samples:
        synteny_record = synteny_sample_index.get(sample, {})
        observed_str, match_order, contig_count, inversions, translocations, status, notes = derive_gene_order(
            sample,
            reference_entries,
            final_calls_per_sample.get(sample, {}),
            synteny_record,
        )
        gene_order_rows.append(
            [
                sample,
                observed_str,
                match_order,
                str(contig_count),
                ", ".join(inversions),
                ", ".join(translocations),
                status,
                synteny_record.get("N-gap runs (>=10bp)", "0"),
                notes,
            ]
        )

    for path in (gene_order_tsv, gene_order_multiqc_tsv):
        with pathlib.Path(path).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(gene_order_header)
            writer.writerows(gene_order_rows)

    logger.info(
        "Wrote coordinate presence matrix with {} sample(s) and {} feature column(s).",
        len(samples),
        len(reference_genes),
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    set_logger(bool(arguments["--verbose"]), bool(arguments["--quiet"]))
    sys.exit(
        build_coordinate_presence_table(
            reference_features=require_option(
                arguments["--reference-features"], "--reference-features"
            ),
            liftoff_paths=sorted(glob.glob(arguments["--liftoff-glob"] or "*.liftoff.summary.tsv")),
            tblastn_paths=sorted(glob.glob(arguments["--tblastn-glob"] or "*.tblastn.summary.tsv")),
            synteny_feature_paths=sorted(
                glob.glob(arguments["--synteny-feature-glob"] or "*.synteny.features.tsv")
            ),
            synteny_sample_paths=sorted(
                glob.glob(arguments["--synteny-sample-glob"] or "*.synteny.sample.tsv")
            ),
            presence_tsv=require_option(
                arguments["--presence-tsv"], "--presence-tsv"
            ),
            presence_detail_tsv=require_option(
                arguments["--presence-detail-tsv"], "--presence-detail-tsv"
            ),
            gene_order_tsv=require_option(
                arguments["--gene-order-tsv"], "--gene-order-tsv"
            ),
            presence_multiqc_tsv=require_option(
                arguments["--presence-multiqc-tsv"], "--presence-multiqc-tsv"
            ),
            gene_order_multiqc_tsv=require_option(
                arguments["--gene-order-multiqc-tsv"], "--gene-order-multiqc-tsv"
            ),
        )
    )
