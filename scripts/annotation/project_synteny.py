#!/usr/bin/env python3
"""
Project reference feature coordinates onto a consensus via a minimap2 PAF.

The PAF must be produced with `--cs` enabled so we can recover per-block identity.
Each reference feature is projected onto the consensus via the alignment blocks; we
compute the fraction of the reference feature covered by alignment, the apparent
strand on the consensus, the contig hit, and whether the feature is split across
contigs. The script also emits one summary row characterising the sample's overall
collinearity with the reference.

Usage:
    project_synteny.py [options]

Options:
    --sample LABEL              Sample identifier (required).
    --assembler LABEL           Assembler label (required).
    --paf PATH                  minimap2 PAF file (required, ref vs consensus).
    --reference-features PATH   Reference features TSV (required).
    --consensus-fasta PATH      Consensus FASTA (used to compute N-gap stats).
    --feature-summary-tsv PATH  Per-feature projection TSV (required).
    --sample-summary-tsv PATH   Per-sample structural-status TSV (required).
    --min-block-identity FLOAT  Drop alignment blocks below this identity [default: 0.85].
    --min-feature-cov FLOAT     Coverage at/above which to call `full` [default: 0.50].
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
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
    if value is None or value == "":
        raise SystemExit(f"Missing required option `{option_name}`.")
    return value


def parse_paf(path: pathlib.Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    if not path.exists() or path.stat().st_size == 0:
        return rows
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 12:
                continue
            try:
                row = {
                    "qname": fields[0],
                    "qlen": int(fields[1]),
                    "qstart": int(fields[2]),
                    "qend": int(fields[3]),
                    "strand": fields[4],
                    "tname": fields[5],
                    "tlen": int(fields[6]),
                    "tstart": int(fields[7]),
                    "tend": int(fields[8]),
                    "matches": int(fields[9]),
                    "alen": int(fields[10]),
                    "mapq": int(fields[11]),
                }
            except ValueError:
                continue
            for token in fields[12:]:
                if token.startswith("NM:i:"):
                    row["nm"] = int(token[5:])
                elif token.startswith("cs:Z:"):
                    row["cs"] = token[5:]
                elif token.startswith("tp:A:"):
                    row["tp"] = token[5:]
            rows.append(row)
    return rows


def block_identity(block: dict[str, object]) -> float:
    alen = block.get("alen", 0) or 0
    matches = block.get("matches", 0) or 0
    if not alen:
        return 0.0
    return float(matches) / float(alen)


def read_reference_features(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(row) for row in reader]


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [intervals[0]]
    for start, end in intervals[1:]:
        prev_start, prev_end = merged[-1]
        if start <= prev_end:
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return merged


def covered_length(intervals: list[tuple[int, int]]) -> int:
    return sum(end - start for start, end in intervals)


def count_n_runs(seq: str, min_len: int = 10) -> int:
    return sum(1 for match in re.finditer(r"N{%d,}" % min_len, seq.upper()))


def load_consensus(path: pathlib.Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    if not path or not path.exists():
        return sequences
    current_name: str | None = None
    current: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    sequences[current_name] = "".join(current)
                current_name = line[1:].split()[0]
                current = []
            else:
                current.append(line.strip())
    if current_name is not None:
        sequences[current_name] = "".join(current)
    return sequences


def project_feature(
    feature: dict[str, str], blocks: list[dict[str, object]]
) -> dict[str, object]:
    """Project one reference feature using a list of qualifying alignment blocks."""
    feature_start = int(feature["start"])
    feature_end = int(feature["end"])
    feature_length = max(1, feature_end - feature_start + 1)
    feature_strand = feature.get("strand", "+")

    ref_intervals: list[tuple[int, int]] = []
    per_contig_intervals: dict[str, list[tuple[int, int]]] = {}
    contig_weight: dict[str, int] = {}
    strand_votes = {"+": 0, "-": 0}

    for block in blocks:
        ref_start_block = int(block["qstart"]) + 1
        ref_end_block = int(block["qend"])
        overlap_start = max(ref_start_block, feature_start)
        overlap_end = min(ref_end_block, feature_end)
        if overlap_start > overlap_end:
            continue
        ref_intervals.append((overlap_start - 1, overlap_end))
        block_len = ref_end_block - ref_start_block + 1
        if block_len <= 0:
            continue
        offset_start = overlap_start - ref_start_block
        offset_end = overlap_end - ref_start_block + 1
        if block["strand"] == "-":
            target_start = int(block["tstart"]) + (block_len - offset_end)
            target_end = int(block["tstart"]) + (block_len - offset_start)
        else:
            target_start = int(block["tstart"]) + offset_start
            target_end = int(block["tstart"]) + offset_end
        contig = block["tname"]
        per_contig_intervals.setdefault(contig, []).append((target_start, target_end))
        weight = overlap_end - overlap_start + 1
        contig_weight[contig] = contig_weight.get(contig, 0) + weight
        strand_votes[block["strand"]] = strand_votes.get(block["strand"], 0) + weight

    merged_ref = merge_intervals(ref_intervals)
    fraction_covered = min(1.0, covered_length(merged_ref) / float(feature_length))

    if not per_contig_intervals:
        return {
            "fraction_covered": 0.0,
            "contigs": [],
            "primary_contig": "",
            "target_start": "",
            "target_end": "",
            "strand": "",
            "n_blocks": 0,
            "split": False,
        }

    primary_contig = max(contig_weight, key=contig_weight.get)
    primary_strand = max(strand_votes, key=strand_votes.get)
    relative_strand = "+" if primary_strand == feature_strand else "-"

    primary_intervals = per_contig_intervals[primary_contig]
    target_start = min(start for start, _ in primary_intervals)
    target_end = max(end for _, end in primary_intervals)

    return {
        "fraction_covered": fraction_covered,
        "contigs": sorted(contig_weight.keys()),
        "primary_contig": primary_contig,
        "target_start": target_start + 1,
        "target_end": target_end,
        "strand": relative_strand,
        "n_blocks": len(blocks),
        "split": len(contig_weight) > 1,
    }


def call_status(fraction: float, min_full: float) -> str:
    if fraction >= min_full:
        return "full"
    if fraction >= 0.10:
        return "partial"
    return "absent"


def structural_status(
    per_feature: list[dict[str, object]],
    expected_order: list[str],
    primary_contig_counts: dict[str, int],
    n_gap_runs: int,
) -> tuple[str, str, list[str], list[str], int, str]:
    """Return (status, observed_order_str, inversions, translocations, contig_count, notes)."""
    present = [row for row in per_feature if row["call"] != "absent"]
    absent = [row["gene_name"] for row in per_feature if row["call"] == "absent"]

    primary_contigs = {row["primary_contig"] for row in present if row["primary_contig"]}
    contig_count = len(primary_contigs)

    strand_calls = {row["strand"] for row in present if row["strand"]}
    inversions = [row["gene_name"] for row in present if row["strand"] == "-"]

    # Observed order on the consensus by sorting present features by primary contig + start.
    ordered = sorted(
        (row for row in present if row["primary_contig"]),
        key=lambda row: (row["primary_contig"], row["target_start_int"], row["gene_name"]),
    )
    observed_seq = [row["gene_name"] for row in ordered]
    expected_present = [g for g in expected_order if g in observed_seq]
    translocations: list[str] = []
    if observed_seq != expected_present:
        translocations = [
            g for g, e in zip(observed_seq, expected_present) if g != e
        ] or list(observed_seq)

    observed_str_tokens: list[str] = []
    for row in ordered:
        token = row["gene_name"]
        if row["strand"] == "-":
            token = f"-{token}"
        observed_str_tokens.append(token)
    observed_str = ", ".join(observed_str_tokens) if observed_str_tokens else ""

    if absent:
        status = "incomplete"
    elif contig_count > 1:
        status = "multi_contig"
    elif inversions and translocations:
        status = "rearranged"
    elif inversions:
        status = "inversion"
    elif translocations:
        status = "translocation"
    elif n_gap_runs > 0:
        status = "gap_only"
    else:
        status = "collinear"

    notes_parts: list[str] = []
    if absent:
        notes_parts.append(f"absent: {', '.join(absent)}")
    if inversions:
        notes_parts.append(f"reverse-strand on consensus: {', '.join(sorted(set(inversions)))}")
    if contig_count > 1:
        notes_parts.append(f"features split across {contig_count} contigs")
    if n_gap_runs > 0:
        notes_parts.append(f"{n_gap_runs} N-gap run(s) ≥10 bp")
    notes = "; ".join(notes_parts)
    return status, observed_str, inversions, translocations, contig_count, notes


def project_synteny(
    sample: str,
    assembler: str,
    paf_path: str,
    reference_features: str,
    consensus_fasta: str | None,
    feature_summary_tsv: str,
    sample_summary_tsv: str,
    min_block_identity: float,
    min_feature_cov: float,
) -> int:
    raw_blocks = parse_paf(pathlib.Path(paf_path))
    blocks = [block for block in raw_blocks if block_identity(block) >= min_block_identity]
    by_ref: dict[str, list[dict[str, object]]] = {}
    for block in blocks:
        by_ref.setdefault(block["qname"], []).append(block)

    features = read_reference_features(pathlib.Path(reference_features))
    if not features:
        raise SystemExit(
            f"Reference features TSV `{reference_features}` has no rows."
        )

    sample_label = f"{sample}.{assembler}"
    feature_rows: list[list[str]] = []
    per_feature_records: list[dict[str, object]] = []
    primary_contig_counts: dict[str, int] = {}

    for feature in features:
        accession = feature.get("accession", "")
        gene = feature.get("gene_name", "")
        if not gene:
            continue
        relevant_blocks = by_ref.get(accession, []) if accession else []
        projection = project_feature(feature, relevant_blocks)
        call = call_status(projection["fraction_covered"], min_feature_cov)
        per_feature_records.append(
            {
                "gene_name": gene,
                "call": call,
                "fraction_covered": projection["fraction_covered"],
                "primary_contig": projection["primary_contig"],
                "target_start_int": projection["target_start"] or 10**12,
                "target_end_int": projection["target_end"] or 0,
                "strand": projection["strand"],
                "split": projection["split"],
            }
        )
        if projection["primary_contig"]:
            primary_contig_counts[projection["primary_contig"]] = (
                primary_contig_counts.get(projection["primary_contig"], 0) + 1
            )
        feature_rows.append(
            [
                sample_label,
                assembler,
                gene,
                call,
                projection["primary_contig"],
                str(projection["target_start"]),
                str(projection["target_end"]),
                projection["strand"],
                f"{projection['fraction_covered']:.3f}",
                ";".join(projection["contigs"]),
                "yes" if projection["split"] else "no",
                str(projection["n_blocks"]),
            ]
        )

    header = [
        "Sample",
        "Assembler",
        "gene_name",
        "call",
        "primary_contig",
        "projected_start",
        "projected_end",
        "strand_vs_reference",
        "fraction_covered",
        "all_contigs",
        "split_across_contigs",
        "n_supporting_blocks",
    ]
    with pathlib.Path(feature_summary_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(feature_rows)

    sequences = load_consensus(pathlib.Path(consensus_fasta)) if consensus_fasta else {}
    n_runs = 0
    for record in per_feature_records:
        contig = record.get("primary_contig", "")
        if not contig or contig not in sequences:
            continue
        seq = sequences[contig]
        start = max(0, int(record["target_start_int"]) - 1)
        end = max(start, int(record["target_end_int"]))
        n_runs += count_n_runs(seq[start:end])

    expected_order = [feat["gene_name"] for feat in features if feat.get("gene_name")]
    status, observed_str, inversions, translocations, contig_count, notes = structural_status(
        per_feature_records, expected_order, primary_contig_counts, n_runs
    )

    expected_present = [g for g in expected_order if any(
        r["gene_name"] == g and r["call"] != "absent" for r in per_feature_records
    )]
    observed_present = [r["gene_name"] for r in per_feature_records if r["call"] != "absent"]
    match_order = "yes" if observed_present == expected_present else "no"

    with pathlib.Path(sample_summary_tsv).open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Observed order",
                "Match reference order?",
                "Contigs spanning HEV",
                "Inversions",
                "Translocations",
                "Structural status",
                "N-gap runs (>=10bp)",
                "Notes",
            ]
        )
        writer.writerow(
            [
                sample_label,
                assembler,
                observed_str,
                match_order,
                str(contig_count),
                ", ".join(sorted(set(inversions))),
                ", ".join(sorted(set(translocations))),
                status,
                str(n_runs),
                notes,
            ]
        )
    logger.info("Sample `{}` synteny status: {}", sample_label, status)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    set_logger(bool(arguments["--verbose"]), bool(arguments["--quiet"]))
    sys.exit(
        project_synteny(
            sample=require_option(arguments["--sample"], "--sample"),
            assembler=require_option(arguments["--assembler"], "--assembler"),
            paf_path=require_option(arguments["--paf"], "--paf"),
            reference_features=require_option(
                arguments["--reference-features"], "--reference-features"
            ),
            consensus_fasta=arguments["--consensus-fasta"],
            feature_summary_tsv=require_option(
                arguments["--feature-summary-tsv"], "--feature-summary-tsv"
            ),
            sample_summary_tsv=require_option(
                arguments["--sample-summary-tsv"], "--sample-summary-tsv"
            ),
            min_block_identity=float(arguments["--min-block-identity"] or 0.85),
            min_feature_cov=float(arguments["--min-feature-cov"] or 0.50),
        )
    )
