#!/usr/bin/env python3
"""
Build a sample-specific HEV draft from supported contigs.

Usage:
    build_sample_specific_reference.py [options] <sample_id> <assembler>
        <assembly_fasta> <contig_hits_tsv> <gap_size> <published_relative_path>

Arguments:
    <sample_id>               Sample identifier.
    <assembler>               Assembler name.
    <assembly_fasta>          Assembly FASTA file.
    <contig_hits_tsv>         Per-contig HEV hit table.
    <gap_size>                Maximum gap size used when joining contigs.
    <published_relative_path> Run-relative path of the published draft FASTA.

Options:
    --ambiguity-bitscore-fraction FLOAT  Fraction of the best reference support
                                         above which the sample is considered
                                         reference-ambiguous [default: 0.95].
    --overlap-min-bp INT                 Minimum reference-overlap size that
                                         triggers overlap reconciliation
                                         [default: 50].
    --overlap-min-identity FLOAT         Minimum overlap identity required to
                                         merge two overlapping segments
                                         [default: 98].
    -f --draft-fasta PATH                Write the draft FASTA to PATH.
    -j --summary-json PATH               Write the draft provenance JSON to PATH.
    -t --summary-tsv PATH                Write the draft provenance TSV to PATH.
    -v --verbose                         Enable verbose logging.
    -q --quiet                           Suppress log output.
    -V --version                         Show the script version and exit.
    -h --help                            Show this help message and exit.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
from dataclasses import dataclass

from docopt import docopt
from loguru import logger


VERSION = "0.2.0"


@dataclass
class FastaRecord:
    name: str
    sequence: str


@dataclass
class Segment:
    contig_ids: list[str]
    sequence: str
    ref_start: int
    ref_end: int
    orientation: str
    bitscore: float
    aligned_length: int
    source_count: int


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


def read_fasta(path: pathlib.Path) -> dict[str, FastaRecord]:
    records: dict[str, FastaRecord] = {}
    current_name = ""
    chunks: list[str] = []
    if not path.exists() or path.stat().st_size == 0:
        return records
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name:
                    records[current_name] = FastaRecord(current_name, "".join(chunks))
                current_name = line[1:].split()[0]
                chunks = []
                continue
            chunks.append(line)
    if current_name:
        records[current_name] = FastaRecord(current_name, "".join(chunks))
    return records


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return sequence.translate(table)[::-1]


def read_contig_hits(path: pathlib.Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    if not path.exists() or path.stat().st_size == 0:
        return rows
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows.append(dict(row))
    return rows


def n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    ordered = sorted(lengths, reverse=True)
    half = sum(ordered) / 2.0
    running = 0
    for length in ordered:
        running += length
        if running >= half:
            return length
    return 0


def score_reference(rows: list[dict[str, str]]) -> list[tuple[str, float]]:
    by_reference: dict[str, float] = {}
    for row in rows:
        reference = row["Best reference"]
        by_reference[reference] = by_reference.get(reference, 0.0) + float(
            row["Best bitscore"]
        )
    return sorted(by_reference.items(), key=lambda item: item[1], reverse=True)


def segment_score(segment: Segment) -> tuple[float, int, int]:
    return (segment.bitscore, segment.aligned_length, len(segment.sequence))


def overlap_identity(left: Segment, right: Segment, overlap_bp: int) -> float:
    compare_len = min(overlap_bp, len(left.sequence), len(right.sequence))
    if compare_len == 0:
        return 0.0
    left_seq = left.sequence[-compare_len:]
    right_seq = right.sequence[:compare_len]
    matches = sum(1 for base_left, base_right in zip(left_seq, right_seq) if base_left == base_right)
    return 100.0 * matches / compare_len


def unique_preserve_order(items: list[str]) -> list[str]:
    seen: set[str] = set()
    ordered: list[str] = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        ordered.append(item)
    return ordered


def build_segment(row: dict[str, str], record: FastaRecord) -> Segment | None:
    qstart = int(row["Query start"])
    qend = int(row["Query end"])
    if qstart < 1 or qend < qstart or qend > len(record.sequence):
        return None
    sequence = record.sequence[qstart - 1 : qend]
    if row["Orientation"] == "reverse":
        sequence = reverse_complement(sequence)
    return Segment(
        contig_ids=[row["Contig"]],
        sequence=sequence,
        ref_start=int(row["Subject start"]),
        ref_end=int(row["Subject end"]),
        orientation=row["Orientation"],
        bitscore=float(row["Best bitscore"]),
        aligned_length=int(row["Best hit length"]),
        source_count=1,
    )


def finalize_draft(
    segments: list[Segment],
    gap_size: int,
) -> tuple[str, int, int]:
    if not segments:
        return "", 0, 0
    pieces = [segments[0].sequence]
    max_reference_gap = 0
    for previous, current in zip(segments, segments[1:]):
        gap_bp = max(0, current.ref_start - previous.ref_end - 1)
        max_reference_gap = max(max_reference_gap, gap_bp)
        if gap_bp:
            pieces.append("N" * min(gap_bp, gap_size))
        pieces.append(current.sequence)
    return "".join(pieces), max_reference_gap, sum(
        segment.ref_end - segment.ref_start + 1 for segment in segments
    )


def build_sample_specific_reference(
    sample_id: str,
    assembler: str,
    assembly_fasta: str,
    contig_hits_tsv: str,
    gap_size: int,
    published_relative_path: str,
    ambiguity_bitscore_fraction: float,
    overlap_min_bp: int,
    overlap_min_identity: float,
    draft_fasta: str,
    summary_json: str,
    summary_tsv: str,
) -> int:
    records = read_fasta(pathlib.Path(assembly_fasta))
    contig_hits = read_contig_hits(pathlib.Path(contig_hits_tsv))

    draft_path = pathlib.Path(draft_fasta)
    draft_path.parent.mkdir(parents=True, exist_ok=True)

    supported_hits = [row for row in contig_hits if row.get("HEV supported") == "yes"]
    eligible_hits = [row for row in contig_hits if row.get("Draft eligible") == "yes"]

    status = "no_hev_contig"
    selected_reference = ""
    used_contigs: list[str] = []
    draft_sequence = ""
    placed_segments: list[Segment] = []
    overlap_merge_count = 0
    overlap_conflict_count = 0
    trimmed_lengths: list[int] = []
    discarded_ambiguous_contig_count = max(len(supported_hits) - len(eligible_hits), 0)

    maximum_reference_gap_bp = 0
    reference_covered_bp = 0
    selected_reference_length_bp = 0
    conflict_left_contigs: list[str] = []
    conflict_right_contigs: list[str] = []
    conflict_left_ref_interval = ""
    conflict_right_ref_interval = ""
    conflict_left_orientation = ""
    conflict_right_orientation = ""
    conflict_overlap_bp = 0
    conflict_overlap_identity_pct = 0.0

    if eligible_hits:
        ordered_references = score_reference(eligible_hits)
        if (
            len(ordered_references) > 1
            and ordered_references[1][1] >= ambiguity_bitscore_fraction * ordered_references[0][1]
        ):
            status = "ambiguous_hev_contigs"
        else:
            selected_reference = ordered_references[0][0]
            compatible_rows = [
                row
                for row in eligible_hits
                if row["Best reference"] == selected_reference
            ]
            selected_reference_length_bp = max(
                (int(row.get("Reference length", "0") or "0") for row in compatible_rows),
                default=0,
            )
            segments: list[Segment] = []
            for row in compatible_rows:
                record = records.get(row["Contig"])
                if record is None:
                    continue
                segment = build_segment(row, record)
                if segment is None:
                    continue
                segments.append(segment)
                trimmed_lengths.append(len(segment.sequence))

            segments.sort(
                key=lambda segment: (
                    segment.ref_start,
                    segment.ref_end,
                    -segment.bitscore,
                )
            )

            layout_conflict = False
            for segment in segments:
                if not placed_segments:
                    placed_segments.append(segment)
                    continue

                previous = placed_segments[-1]
                if segment.ref_start > previous.ref_end:
                    placed_segments.append(segment)
                    continue

                overlap_bp = min(previous.ref_end, segment.ref_end) - max(
                    previous.ref_start, segment.ref_start
                ) + 1
                if overlap_bp <= 0:
                    placed_segments.append(segment)
                    continue

                is_nested = (
                    segment.ref_end <= previous.ref_end
                    or (
                        segment.ref_start == previous.ref_start
                        and previous.ref_end <= segment.ref_end
                    )
                )
                if is_nested:
                    better = max([previous, segment], key=segment_score)
                    placed_segments[-1] = better
                    continue

                if overlap_bp >= overlap_min_bp:
                    identity = overlap_identity(previous, segment, overlap_bp)
                    if identity >= overlap_min_identity:
                        overlap_merge_count += 1
                        placed_segments[-1] = Segment(
                            contig_ids=unique_preserve_order(
                                previous.contig_ids + segment.contig_ids
                            ),
                            sequence=previous.sequence + segment.sequence[min(overlap_bp, len(segment.sequence)) :],
                            ref_start=previous.ref_start,
                            ref_end=max(previous.ref_end, segment.ref_end),
                            orientation=(
                                previous.orientation
                                if previous.orientation == segment.orientation
                                else "mixed"
                            ),
                            bitscore=max(previous.bitscore, segment.bitscore),
                            aligned_length=max(
                                previous.aligned_length,
                                segment.aligned_length,
                            ),
                            source_count=previous.source_count + segment.source_count,
                        )
                        continue

                overlap_conflict_count += 1
                conflict_left_contigs = unique_preserve_order(previous.contig_ids)
                conflict_right_contigs = unique_preserve_order(segment.contig_ids)
                conflict_left_ref_interval = f"{previous.ref_start}-{previous.ref_end}"
                conflict_right_ref_interval = f"{segment.ref_start}-{segment.ref_end}"
                conflict_left_orientation = previous.orientation
                conflict_right_orientation = segment.orientation
                conflict_overlap_bp = overlap_bp
                conflict_overlap_identity_pct = round(
                    overlap_identity(previous, segment, overlap_bp), 2
                )
                layout_conflict = True
                break

            if layout_conflict:
                status = "conflicting_hev_layout"
                placed_segments = []
            elif placed_segments:
                draft_sequence, maximum_reference_gap_bp, reference_covered_bp = finalize_draft(
                    placed_segments,
                    gap_size,
                )
                status = "ok" if draft_sequence else "no_hev_contig"
                used_contigs = unique_preserve_order(
                    [contig_id for segment in placed_segments for contig_id in segment.contig_ids]
                )
            else:
                maximum_reference_gap_bp = 0
                reference_covered_bp = 0

    if draft_sequence:
        wrapped = "\n".join(
            draft_sequence[idx : idx + 80] for idx in range(0, len(draft_sequence), 80)
        )
        draft_path.write_text(
            f">{sample_id}|{assembler}|draft\n{wrapped}\n",
            encoding="utf-8",
        )
    else:
        draft_path.write_text("", encoding="utf-8")

    strongest_bitscore = max(
        (float(row["Best bitscore"]) for row in eligible_hits if row["Best reference"] == selected_reference),
        default=0.0,
    )
    used_segment_lengths = [len(segment.sequence) for segment in placed_segments]
    summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "status": status,
        "selected_reference": selected_reference,
        "selected_reference_length_bp": selected_reference_length_bp,
        "used_contig_count": len(used_contigs),
        "used_contigs": used_contigs,
        "placed_contig_count": len(placed_segments),
        "trimmed_contig_bp_used": sum(trimmed_lengths),
        "reference_covered_bp": reference_covered_bp,
        "overlap_merge_count": overlap_merge_count,
        "overlap_conflict_count": overlap_conflict_count,
        "maximum_reference_gap_bp": maximum_reference_gap_bp,
        "discarded_ambiguous_contig_count": discarded_ambiguous_contig_count,
        "selected_hev_contig_count": len(used_segment_lengths),
        "selected_hev_total_bp": sum(used_segment_lengths),
        "selected_hev_longest_bp": max(used_segment_lengths) if used_segment_lengths else 0,
        "selected_hev_n50_bp": n50(used_segment_lengths),
        "draft_length_bp": len(draft_sequence),
        "strongest_bitscore": strongest_bitscore,
        "hev_span_bp": sum(
            segment.ref_end - segment.ref_start + 1 for segment in placed_segments
        ),
        "conflict_left_contigs": conflict_left_contigs,
        "conflict_right_contigs": conflict_right_contigs,
        "conflict_left_ref_interval": conflict_left_ref_interval,
        "conflict_right_ref_interval": conflict_right_ref_interval,
        "conflict_left_orientation": conflict_left_orientation,
        "conflict_right_orientation": conflict_right_orientation,
        "conflict_overlap_bp": conflict_overlap_bp,
        "conflict_overlap_identity_pct": conflict_overlap_identity_pct,
        "draft_relative_path": published_relative_path,
    }
    pathlib.Path(summary_json).write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    with pathlib.Path(summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Status",
                "Selected reference",
                "Selected reference length bp",
                "Used contigs",
                "Placed contigs",
                "Trimmed contig bp used",
                "Reference covered bp",
                "Overlap merges",
                "Overlap conflicts",
                "Maximum reference gap bp",
                "Discarded ambiguous contigs",
                "Selected HEV contigs",
                "Selected HEV total bp",
                "Selected HEV longest bp",
                "Selected HEV N50 bp",
                "Conflict left contigs",
                "Conflict right contigs",
                "Conflict left ref interval",
                "Conflict right ref interval",
                "Conflict left orientation",
                "Conflict right orientation",
                "Conflict overlap bp",
                "Conflict overlap identity (%)",
                "Draft length bp",
                "Draft FASTA",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                status,
                selected_reference,
                selected_reference_length_bp,
                ",".join(used_contigs),
                summary["placed_contig_count"],
                summary["trimmed_contig_bp_used"],
                summary["reference_covered_bp"],
                overlap_merge_count,
                overlap_conflict_count,
                maximum_reference_gap_bp,
                discarded_ambiguous_contig_count,
                summary["selected_hev_contig_count"],
                summary["selected_hev_total_bp"],
                summary["selected_hev_longest_bp"],
                summary["selected_hev_n50_bp"],
                ",".join(conflict_left_contigs),
                ",".join(conflict_right_contigs),
                conflict_left_ref_interval,
                conflict_right_ref_interval,
                conflict_left_orientation,
                conflict_right_orientation,
                conflict_overlap_bp,
                f"{conflict_overlap_identity_pct:.2f}",
                len(draft_sequence),
                published_relative_path,
            ]
        )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sample_id = str(arguments["<sample_id>"])
    assembler = str(arguments["<assembler>"])
    assembly_fasta = str(arguments["<assembly_fasta>"])
    contig_hits_tsv = str(arguments["<contig_hits_tsv>"])
    gap_size = int(arguments["<gap_size>"])
    published_relative_path = str(arguments["<published_relative_path>"])
    ambiguity_bitscore_fraction = float(arguments["--ambiguity-bitscore-fraction"])
    overlap_min_bp = int(arguments["--overlap-min-bp"])
    overlap_min_identity = float(arguments["--overlap-min-identity"])
    draft_fasta = require_option(arguments["--draft-fasta"], "--draft-fasta")
    summary_json = require_option(arguments["--summary-json"], "--summary-json")
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")

    sys.exit(
        build_sample_specific_reference(
            sample_id=sample_id,
            assembler=assembler,
            assembly_fasta=assembly_fasta,
            contig_hits_tsv=contig_hits_tsv,
            gap_size=gap_size,
            published_relative_path=published_relative_path,
            ambiguity_bitscore_fraction=ambiguity_bitscore_fraction,
            overlap_min_bp=overlap_min_bp,
            overlap_min_identity=overlap_min_identity,
            draft_fasta=draft_fasta,
            summary_json=summary_json,
            summary_tsv=summary_tsv,
        )
    )
