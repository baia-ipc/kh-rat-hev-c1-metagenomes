#!/usr/bin/env python3
"""
Normalize classifier output and extract paired reads retained for assembly.

Usage:
    classify_and_extract_reads.py [options] <sample_id> <classifier>
        <classification_tsv> <report_tsv> <db_path> <read1_fastq> <read2_fastq>
        <viral_root_taxid> <output_read1> <output_read2>

Arguments:
    <sample_id>          Sample identifier.
    <classifier>         Classifier backend: `kraken2` or `centrifuge`.
    <classification_tsv> Raw classifier output.
    <report_tsv>         Raw classifier report file.
    <db_path>            Classifier database directory.
    <read1_fastq>        Input read 1 FASTQ.
    <read2_fastq>        Input read 2 FASTQ.
    <viral_root_taxid>   Taxonomy ID used for viral extraction.
    <output_read1>       Output retained read 1 FASTQ.
    <output_read2>       Output retained read 2 FASTQ.

Options:
    --hev-c1-taxid TAXID   Taxonomy ID for the Hepeviridae bucket
                           [default: 3079366].
    -j --summary-json PATH  Write the normalized summary JSON to PATH.
    -t --summary-tsv PATH   Write the normalized summary TSV to PATH.
    -v --verbose            Enable verbose logging.
    -q --quiet              Suppress log output.
    -V --version            Show the script version and exit.
    -h --help               Show this help message and exit.
"""

from __future__ import annotations

import csv
import gzip
import json
import pathlib
import sys
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterator

from docopt import docopt
from loguru import logger

from taxonomy_categories import CATEGORY_ORDER
from taxonomy_categories import classify_taxid
from taxonomy_categories import descends_from
from taxonomy_categories import find_nodes_file
from taxonomy_categories import read_taxonomy_parents


VERSION = "0.2.0"


@dataclass
class CategoryStats:
    read_count: int = 0
    base_count: int = 0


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


def open_text(path: pathlib.Path, mode: str):
    if path.suffix == ".gz":
        return gzip.open(path, mode + "t", encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def normalize_read_id(read_id: str) -> str:
    token = read_id.split()[0]
    if token.endswith("/1") or token.endswith("/2"):
        token = token[:-2]
    return token


def kraken_assignments(
    classification_tsv: pathlib.Path,
) -> dict[str, tuple[str, bool]]:
    assignments: dict[str, tuple[str, bool]] = {}
    with classification_tsv.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            status = fields[0]
            read_id = normalize_read_id(fields[1])
            taxid = fields[2].strip()
            if read_id:
                assignments[read_id] = (taxid, status == "C")
    return assignments


def centrifuge_assignments(
    classification_tsv: pathlib.Path,
) -> dict[str, tuple[str, bool]]:
    assignments: dict[str, tuple[int, int, str, bool]] = {}
    with classification_tsv.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            read_id = normalize_read_id(row.get("readID", ""))
            if not read_id:
                continue
            taxid = str(row.get("taxID", "0")).strip()
            classified = taxid not in {"", "0"}
            score = int(float(row.get("score", "0") or "0"))
            hit_length = int(float(row.get("hitLength", "0") or "0"))
            current = assignments.get(read_id)
            candidate = (score, hit_length, taxid, classified)
            if current is None or candidate > current:
                assignments[read_id] = candidate
    return {
        read_id: (taxid, classified)
        for read_id, (_score, _hit_length, taxid, classified) in assignments.items()
    }


def load_assignments(
    classifier: str,
    classification_tsv: pathlib.Path,
) -> dict[str, tuple[str, bool]]:
    if classifier == "kraken2":
        return kraken_assignments(classification_tsv)
    if classifier == "centrifuge":
        return centrifuge_assignments(classification_tsv)
    raise SystemExit(f"Unsupported classifier `{classifier}`.")


def iter_fastq(path: pathlib.Path) -> Iterator[tuple[str, str, str, str]]:
    with open_text(path, "r") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not quality:
                raise SystemExit(f"Malformed FASTQ record in `{path}`.")
            yield header, sequence, plus, quality


def category_dict() -> dict[str, CategoryStats]:
    return {category: CategoryStats() for category in CATEGORY_ORDER}


def load_taxon_names(
    classifier: str,
    report_tsv: pathlib.Path,
) -> dict[str, str]:
    names: dict[str, str] = {}
    if not report_tsv.exists() or report_tsv.stat().st_size == 0:
        return names
    with report_tsv.open("r", encoding="utf-8") as handle:
        if classifier == "kraken2":
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 6:
                    continue
                taxid = fields[4].strip()
                taxon_name = fields[5].strip()
                if taxid and taxon_name:
                    names[taxid] = taxon_name
        elif classifier == "centrifuge":
            reader = csv.reader(handle, delimiter="\t")
            for row in reader:
                if len(row) < 2:
                    continue
                taxon_name = row[0].strip()
                taxid = row[1].strip()
                if taxid and taxon_name:
                    names[taxid] = taxon_name
    return names


def summarize_other_viruses_taxonomy(
    counts_by_taxid: dict[str, int],
    names_by_taxid: dict[str, str],
    unit_label: str,
) -> str:
    if not counts_by_taxid:
        return ""
    ordered = sorted(
        counts_by_taxid.items(),
        key=lambda item: (-item[1], names_by_taxid.get(item[0], item[0])),
    )
    notes = [
        f"{names_by_taxid.get(taxid, taxid)} ({count} {unit_label})"
        for taxid, count in ordered[:5]
    ]
    if len(ordered) > 5:
        notes.append(f"+{len(ordered) - 5} more")
    return "; ".join(notes)


def classify_and_extract_reads(
    sample_id: str,
    classifier: str,
    classification_tsv: str,
    report_tsv: str,
    db_path: str,
    read1_fastq: str,
    read2_fastq: str,
    viral_root_taxid: str,
    output_read1: str,
    output_read2: str,
    hev_c1_taxid: str,
    summary_json: str,
    summary_tsv: str,
) -> int:
    classification_path = pathlib.Path(classification_tsv)
    db_root = pathlib.Path(db_path)
    parents: dict[str, str] = {}
    extraction_mode = "classified_any"
    nodes_file = find_nodes_file(db_root)
    if nodes_file is not None:
        parents = read_taxonomy_parents(nodes_file)
        extraction_mode = "viral_descendants"

    assignments = load_assignments(classifier, classification_path)

    keep_pair_ids: set[str] = set()
    all_pair_ids: set[str] = set(assignments)
    classified_pair_ids: set[str] = set()

    pair_categories: dict[str, str] = {}
    for read_id, (taxid, classified) in assignments.items():
        if classified:
            classified_pair_ids.add(read_id)
        if parents:
            category = classify_taxid(taxid, parents, hev_c1_taxid=hev_c1_taxid)
            if category is not None:
                pair_categories[read_id] = category
        if extraction_mode == "viral_descendants":
            if classified and descends_from(taxid, viral_root_taxid, parents):
                keep_pair_ids.add(read_id)
        elif classified:
            keep_pair_ids.add(read_id)

    retained_pairs = 0
    total_pairs = 0
    retained_read_count = 0
    retained_base_count = 0
    longest_retained_read = 0
    category_stats = category_dict()
    other_viruses_by_taxid: dict[str, int] = defaultdict(int)
    taxon_names = load_taxon_names(classifier, pathlib.Path(report_tsv))

    output_read1_path = pathlib.Path(output_read1)
    output_read2_path = pathlib.Path(output_read2)
    output_read1_path.parent.mkdir(parents=True, exist_ok=True)
    output_read2_path.parent.mkdir(parents=True, exist_ok=True)

    with open_text(output_read1_path, "w") as out1, open_text(output_read2_path, "w") as out2:
        for record1, record2 in zip(
            iter_fastq(pathlib.Path(read1_fastq)),
            iter_fastq(pathlib.Path(read2_fastq)),
        ):
            total_pairs += 1
            pair_id = normalize_read_id(record1[0][1:].strip())
            pair_id2 = normalize_read_id(record2[0][1:].strip())
            if pair_id != pair_id2:
                raise SystemExit(
                    f"Mismatched paired FASTQ record identifiers in `{read1_fastq}` "
                    f"and `{read2_fastq}`: `{pair_id}` vs `{pair_id2}`."
                )
            all_pair_ids.add(pair_id)
            read_lengths = (len(record1[1].strip()), len(record2[1].strip()))
            category = pair_categories.get(pair_id)
            if category is not None:
                category_stats[category].read_count += 2
                category_stats[category].base_count += sum(read_lengths)
                taxid = assignments.get(pair_id, ("0", False))[0]
                if category == "other_viruses" and taxid not in {"", "0"}:
                    other_viruses_by_taxid[taxid] += 1
            if pair_id not in keep_pair_ids:
                continue
            retained_pairs += 1
            retained_read_count += 2
            retained_base_count += sum(read_lengths)
            longest_retained_read = max(longest_retained_read, *read_lengths)
            out1.writelines(record1)
            out2.writelines(record2)

    retained_pct = (100.0 * retained_pairs / total_pairs) if total_pairs else 0.0
    other_viruses_taxonomy = summarize_other_viruses_taxonomy(
        other_viruses_by_taxid,
        taxon_names,
        "pairs",
    )
    summary = {
        "sample_id": sample_id,
        "classifier": classifier,
        "classification_report": report_tsv,
        "db_path": db_path,
        "extraction_mode": extraction_mode,
        "total_pairs": total_pairs,
        "classified_pairs": len(classified_pair_ids),
        "retained_pairs": retained_pairs,
        "retained_pct": round(retained_pct, 2),
        "viral_root_taxid": viral_root_taxid,
        "retained_read_count": retained_read_count,
        "retained_base_count": retained_base_count,
        "longest_retained_read_bp": longest_retained_read,
        "category_stats": {
            category: {
                "read_count": stats.read_count,
                "base_count": stats.base_count,
            }
            for category, stats in category_stats.items()
        },
        "other_viruses_taxonomy": other_viruses_taxonomy,
        "status": "ok" if retained_pairs > 0 else "no_viral_reads",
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
                "Classifier",
                "Extraction mode",
                "Total pairs",
                "Classified pairs",
                "Retained pairs",
                "Retained pairs (%)",
                "Retained reads",
                "Retained bases",
                "Longest retained read bp",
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
                "Other viruses taxonomy",
                "Status",
            ]
        )
        writer.writerow(
            [
                sample_id,
                classifier,
                extraction_mode,
                total_pairs,
                len(classified_pair_ids),
                retained_pairs,
                f"{retained_pct:.2f}",
                retained_read_count,
                retained_base_count,
                longest_retained_read,
                category_stats["human"].read_count,
                category_stats["human"].base_count,
                category_stats["bacteria"].read_count,
                category_stats["bacteria"].base_count,
                category_stats["archaea"].read_count,
                category_stats["archaea"].base_count,
                category_stats["hev_c1_family"].read_count,
                category_stats["hev_c1_family"].base_count,
                category_stats["other_viruses"].read_count,
                category_stats["other_viruses"].base_count,
                other_viruses_taxonomy,
                summary["status"],
            ]
        )
    logger.info(
        f"Retained {retained_pairs} of {total_pairs} pairs for `{sample_id}` "
        f"using `{classifier}`."
    )
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sample_id = str(arguments["<sample_id>"])
    classifier = str(arguments["<classifier>"])
    classification_tsv = str(arguments["<classification_tsv>"])
    report_tsv = str(arguments["<report_tsv>"])
    db_path = str(arguments["<db_path>"])
    read1_fastq = str(arguments["<read1_fastq>"])
    read2_fastq = str(arguments["<read2_fastq>"])
    viral_root_taxid = str(arguments["<viral_root_taxid>"])
    output_read1 = str(arguments["<output_read1>"])
    output_read2 = str(arguments["<output_read2>"])
    hev_c1_taxid = str(arguments["--hev-c1-taxid"])
    summary_json = require_option(arguments["--summary-json"], "--summary-json")
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")

    sys.exit(
        classify_and_extract_reads(
            sample_id=sample_id,
            classifier=classifier,
            classification_tsv=classification_tsv,
            report_tsv=report_tsv,
            db_path=db_path,
            read1_fastq=read1_fastq,
            read2_fastq=read2_fastq,
            viral_root_taxid=viral_root_taxid,
            output_read1=output_read1,
            output_read2=output_read2,
            hev_c1_taxid=hev_c1_taxid,
            summary_json=summary_json,
            summary_tsv=summary_tsv,
        )
    )
