#!/usr/bin/env python3
"""
Screen assembly contigs with minimap2 host alignments, BLASTn HEV hits, and
broad taxonomy.

Usage:
    screen_assembly_contigs.py [options] <sample_id> <assembler> <classifier>
        <classification_tsv> <classification_report_tsv> <db_path>
        <assembly_fasta> <rat_paf> <human_paf> <hev_blast_tsv>

Arguments:
    <sample_id>          Sample identifier.
    <assembler>          Assembler name.
    <classifier>         Classifier backend: `kraken2` or `centrifuge`.
    <classification_tsv> Raw classifier output.
    <classification_report_tsv> Raw classifier report.
    <db_path>            Classifier database path or prefix.
    <assembly_fasta>     Assembly FASTA file.
    <rat_paf>            minimap2 PAF against the rat host reference.
    <human_paf>          minimap2 PAF against the human host reference.
    <hev_blast_tsv>      BLAST tabular hits against the HEV reference panel.

Options:
    --hev-c1-taxid TAXID              Taxonomy ID for the Hepeviridae bucket
                                      [default: 3079366].
    --min-hev-hit-length INT          Minimum HEV alignment length kept for
                                      draft screening [default: 150].
    --min-hev-hit-identity FLOAT      Minimum HEV alignment identity (%) kept
                                      for draft screening [default: 70].
    --min-host-hit-length INT         Minimum host alignment length used to
                                      flag host contigs [default: 300].
    --min-host-hit-identity FLOAT     Minimum host alignment identity (%) used
                                      to flag host contigs [default: 85].
    --min-host-query-coverage FLOAT   Minimum aligned query coverage (%) used
                                      to flag host contigs [default: 50].
    --ambiguity-bitscore-fraction FLOAT  Fraction of the best HEV score above
                                         which an alternative reference makes
                                         a contig draft-ambiguous [default: 0.95].
    -j --summary-json PATH            Write the merged taxonomy summary JSON.
    -t --summary-tsv PATH             Write the merged taxonomy summary TSV.
    --identify-summary-json PATH      Write the HEV-identify summary JSON.
    --identify-summary-tsv PATH       Write the HEV-identify summary TSV.
    --contig-hits-tsv PATH            Write the HEV contig table TSV.
    -v --verbose                      Enable verbose logging.
    -q --quiet                        Suppress log output.
    -V --version                      Show the script version and exit.
    -h --help                         Show this help message and exit.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
from collections import defaultdict
from dataclasses import dataclass

from docopt import docopt
from loguru import logger

from taxonomy_categories import classify_taxid
from taxonomy_categories import find_nodes_file
from taxonomy_categories import read_taxonomy_parents


VERSION = "0.1.0"

CATEGORY_ORDER = [
    "human",
    "rat",
    "bacteria",
    "archaea",
    "hev_c1_family",
    "other_viruses",
]


@dataclass
class CategoryStats:
    contig_count: int = 0
    base_count: int = 0


@dataclass
class PafHit:
    query_name: str
    query_length: int
    query_start: int
    query_end: int
    strand: str
    target_name: str
    target_length: int
    target_start: int
    target_end: int
    matches: int
    block_length: int
    mapq: int

    @property
    def identity_pct(self) -> float:
        if self.block_length <= 0:
            return 0.0
        return 100.0 * self.matches / self.block_length

    @property
    def query_coverage_pct(self) -> float:
        if self.query_length <= 0:
            return 0.0
        return 100.0 * (self.query_end - self.query_start) / self.query_length

    @property
    def target_span(self) -> int:
        return abs(self.target_end - self.target_start)

    @property
    def bitscore_like(self) -> float:
        return float(self.matches)


@dataclass
class BlastHit:
    query_name: str
    target_name: str
    identity_pct: float
    block_length: int
    query_length: int
    target_length: int
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    bitscore_like: float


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


def read_fasta_lengths(path: pathlib.Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    current_name = ""
    current_length = 0
    if not path.exists() or path.stat().st_size == 0:
        return lengths
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name:
                    lengths[current_name] = current_length
                current_name = line[1:].split()[0]
                current_length = 0
                continue
            current_length += len(line)
    if current_name:
        lengths[current_name] = current_length
    return lengths


def load_kraken_assignments(classification_tsv: pathlib.Path) -> dict[str, str]:
    assignments: dict[str, str] = {}
    if not classification_tsv.exists() or classification_tsv.stat().st_size == 0:
        return assignments
    with classification_tsv.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            contig_id = fields[1].split()[0]
            assignments[contig_id] = fields[2].strip()
    return assignments


def load_centrifuge_assignments(classification_tsv: pathlib.Path) -> dict[str, str]:
    assignments: dict[str, tuple[int, int, str]] = {}
    if not classification_tsv.exists() or classification_tsv.stat().st_size == 0:
        return {}
    with classification_tsv.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            contig_id = row.get("readID", "").split()[0]
            if not contig_id:
                continue
            taxid = str(row.get("taxID", "0")).strip()
            score = int(float(row.get("score", "0") or "0"))
            hit_length = int(float(row.get("hitLength", "0") or "0"))
            candidate = (score, hit_length, taxid)
            current = assignments.get(contig_id)
            if current is None or candidate > current:
                assignments[contig_id] = candidate
    return {
        contig_id: taxid
        for contig_id, (_score, _hit_length, taxid) in assignments.items()
    }


def load_assignments(classifier: str, classification_tsv: pathlib.Path) -> dict[str, str]:
    if classifier == "kraken2":
        return load_kraken_assignments(classification_tsv)
    if classifier == "centrifuge":
        return load_centrifuge_assignments(classification_tsv)
    raise SystemExit(f"Unsupported classifier `{classifier}`.")


def read_paf_hits(path: pathlib.Path) -> dict[str, list[PafHit]]:
    hits: dict[str, list[PafHit]] = defaultdict(list)
    if not path.exists() or path.stat().st_size == 0:
        return hits
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            hit = PafHit(
                query_name=fields[0],
                query_length=int(fields[1]),
                query_start=int(fields[2]),
                query_end=int(fields[3]),
                strand=fields[4],
                target_name=fields[5],
                target_length=int(fields[6]),
                target_start=int(fields[7]),
                target_end=int(fields[8]),
                matches=int(fields[9]),
                block_length=int(fields[10]),
                mapq=int(fields[11]),
            )
            hits[hit.query_name].append(hit)
    return hits


def read_blast_hits(path: pathlib.Path) -> dict[str, list[BlastHit]]:
    hits: dict[str, list[BlastHit]] = defaultdict(list)
    if not path.exists() or path.stat().st_size == 0:
        return hits
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) != 12:
                continue
            hit = BlastHit(
                query_name=row[0],
                target_name=row[1],
                identity_pct=float(row[2]),
                block_length=int(row[3]),
                query_length=int(row[4]),
                target_length=int(row[5]),
                query_start=int(row[6]),
                query_end=int(row[7]),
                target_start=int(row[8]),
                target_end=int(row[9]),
                bitscore_like=float(row[11]),
            )
            hits[hit.query_name].append(hit)
    return hits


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
) -> str:
    if not counts_by_taxid:
        return ""
    ordered = sorted(
        counts_by_taxid.items(),
        key=lambda item: (-item[1], names_by_taxid.get(item[0], item[0])),
    )
    notes = [
        f"{names_by_taxid.get(taxid, taxid)} ({count} contigs)"
        for taxid, count in ordered[:5]
    ]
    if len(ordered) > 5:
        notes.append(f"+{len(ordered) - 5} more")
    return "; ".join(notes)


def host_hit_qualifies(
    hit: PafHit,
    min_hit_length: int,
    min_identity: float,
    min_query_coverage: float,
) -> bool:
    return (
        hit.block_length >= min_hit_length
        and hit.identity_pct >= min_identity
        and hit.query_coverage_pct >= min_query_coverage
    )


def hev_hit_qualifies(hit: BlastHit, min_hit_length: int, min_identity: float) -> bool:
    return hit.block_length >= min_hit_length and hit.identity_pct >= min_identity


def paf_sort_key(hit: PafHit) -> tuple[int, int, float, int]:
    return (hit.matches, hit.block_length, hit.identity_pct, hit.mapq)


def choose_best_paf_hit(hits: list[PafHit]) -> PafHit | None:
    if not hits:
        return None
    return max(hits, key=paf_sort_key)


def blast_hit_sort_key(hit: BlastHit) -> tuple[float, int, float]:
    return (hit.bitscore_like, hit.block_length, hit.identity_pct)


def choose_best_blast_hit(hits: list[BlastHit]) -> BlastHit | None:
    if not hits:
        return None
    return max(hits, key=blast_hit_sort_key)


def summarize_blast_references(qualifying_hits: list[BlastHit]) -> tuple[str, dict[str, float]]:
    by_reference: dict[str, float] = defaultdict(float)
    for hit in qualifying_hits:
        by_reference[hit.target_name] = max(by_reference[hit.target_name], hit.bitscore_like)
    summary = ",".join(
        f"{reference}:{score:.2f}"
        for reference, score in sorted(
            by_reference.items(),
            key=lambda item: (-item[1], item[0]),
        )
    )
    return summary, dict(by_reference)


def blast_reference_ambiguity_ratio(best_hit: BlastHit, qualifying_hits: list[BlastHit]) -> float:
    if best_hit.bitscore_like <= 0:
        return 0.0
    competing_scores = [
        hit.bitscore_like
        for hit in qualifying_hits
        if hit.target_name != best_hit.target_name
    ]
    if not competing_scores:
        return 0.0
    return max(competing_scores) / best_hit.bitscore_like


def unique_blast_span(hits: list[BlastHit]) -> int:
    intervals: list[tuple[int, int]] = []
    for hit in hits:
        start = min(hit.target_start, hit.target_end)
        end = max(hit.target_start, hit.target_end)
        intervals.append((start, end))
    if not intervals:
        return 0
    intervals.sort()
    merged: list[list[int]] = [[intervals[0][0], intervals[0][1]]]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return sum(end - start + 1 for start, end in merged)


def blast_orientation(hit: BlastHit) -> str:
    return "reverse" if hit.target_start > hit.target_end else "forward"


def paf_orientation(hit: PafHit) -> str:
    return "reverse" if hit.strand == "-" else "forward"


def screen_assembly_contigs(
    sample_id: str,
    assembler: str,
    classifier: str,
    classification_tsv: str,
    classification_report_tsv: str,
    db_path: str,
    assembly_fasta: str,
    rat_paf: str,
    human_paf: str,
    hev_blast_tsv: str,
    hev_c1_taxid: str,
    min_hev_hit_length: int,
    min_hev_hit_identity: float,
    min_host_hit_length: int,
    min_host_hit_identity: float,
    min_host_query_coverage: float,
    ambiguity_bitscore_fraction: float,
    summary_json: str,
    summary_tsv: str,
    identify_summary_json: str,
    identify_summary_tsv: str,
    contig_hits_tsv: str,
) -> int:
    lengths = read_fasta_lengths(pathlib.Path(assembly_fasta))
    assignments = load_assignments(classifier, pathlib.Path(classification_tsv))
    taxon_names = load_taxon_names(classifier, pathlib.Path(classification_report_tsv))
    rat_hits = read_paf_hits(pathlib.Path(rat_paf))
    human_hits = read_paf_hits(pathlib.Path(human_paf))
    hev_hits = read_blast_hits(pathlib.Path(hev_blast_tsv))

    nodes_file = find_nodes_file(pathlib.Path(db_path))
    parents = read_taxonomy_parents(nodes_file) if nodes_file is not None else {}

    category_stats = {category: CategoryStats() for category in CATEGORY_ORDER}
    contig_rows: list[list[object]] = []
    supported_hev_hits: list[BlastHit] = []
    draft_eligible_hev_hits: list[BlastHit] = []
    strongest_hev_bitscore = 0.0
    best_reference = ""
    other_viruses_by_taxid: dict[str, int] = defaultdict(int)

    for contig_id, contig_length in sorted(lengths.items()):
        qualifying_rat = [
            hit
            for hit in rat_hits.get(contig_id, [])
            if host_hit_qualifies(
                hit,
                min_hit_length=min_host_hit_length,
                min_identity=min_host_hit_identity,
                min_query_coverage=min_host_query_coverage,
            )
        ]
        qualifying_human = [
            hit
            for hit in human_hits.get(contig_id, [])
            if host_hit_qualifies(
                hit,
                min_hit_length=min_host_hit_length,
                min_identity=min_host_hit_identity,
                min_query_coverage=min_host_query_coverage,
            )
        ]

        best_rat = choose_best_paf_hit(qualifying_rat)
        best_human = choose_best_paf_hit(qualifying_human)
        host_category: str | None = None
        if best_rat or best_human:
            if best_rat and best_human:
                host_category = "rat" if paf_sort_key(best_rat) >= paf_sort_key(best_human) else "human"
            else:
                host_category = "rat" if best_rat else "human"

        qualifying_hev = [
            hit
            for hit in hev_hits.get(contig_id, [])
            if hev_hit_qualifies(hit, min_hev_hit_length, min_hev_hit_identity)
        ]
        best_hev = choose_best_blast_hit(qualifying_hev)
        classifier_taxid = assignments.get(contig_id, "0")
        classifier_category = (
            classify_taxid(classifier_taxid, parents, hev_c1_taxid=hev_c1_taxid)
            if parents
            else None
        )

        final_category: str | None = None
        if host_category is not None:
            final_category = host_category
        elif best_hev is not None:
            final_category = "hev_c1_family"
        elif classifier_category in {"bacteria", "archaea", "other_viruses"}:
            final_category = classifier_category

        if final_category is not None:
            category_stats[final_category].contig_count += 1
            category_stats[final_category].base_count += contig_length
            if final_category == "other_viruses" and classifier_taxid not in {"", "0"}:
                other_viruses_by_taxid[classifier_taxid] += 1

        if host_category is not None or best_hev is None:
            continue

        if best_hev.bitscore_like > strongest_hev_bitscore:
            strongest_hev_bitscore = best_hev.bitscore_like
            best_reference = best_hev.target_name

        ambiguity_ratio = blast_reference_ambiguity_ratio(best_hev, qualifying_hev)
        draft_eligible = ambiguity_ratio < ambiguity_bitscore_fraction
        qualifying_reference_summary, _reference_scores = summarize_blast_references(qualifying_hev)
        supported_hev_hits.append(best_hev)
        if draft_eligible:
            draft_eligible_hev_hits.append(best_hev)

        contig_rows.append(
            [
                sample_id,
                assembler,
                contig_id,
                best_hev.target_name,
                f"{best_hev.identity_pct:.2f}",
                best_hev.block_length,
                contig_length,
                best_hev.target_length,
                min(best_hev.query_start, best_hev.query_end),
                max(best_hev.query_start, best_hev.query_end),
                min(best_hev.target_start, best_hev.target_end),
                max(best_hev.target_start, best_hev.target_end),
                blast_orientation(best_hev),
                f"{best_hev.bitscore_like:.2f}",
                f"{ambiguity_ratio:.4f}",
                qualifying_reference_summary,
                "yes" if draft_eligible else "no",
                "yes",
            ]
        )

    if draft_eligible_hev_hits:
        strongest_hev_bitscore = max(hit.bitscore_like for hit in draft_eligible_hev_hits)
        best_reference = max(draft_eligible_hev_hits, key=blast_hit_sort_key).target_name

    identify_status = "ok" if draft_eligible_hev_hits else "no_hev_contig"
    if supported_hev_hits and not draft_eligible_hev_hits:
        identify_status = "ambiguous_hev_contigs"

    summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "classifier": classifier,
        "category_stats": {
            category: {
                "contig_count": stats.contig_count,
                "base_count": stats.base_count,
            }
            for category, stats in category_stats.items()
        },
        "other_viruses_taxonomy": summarize_other_viruses_taxonomy(
            other_viruses_by_taxid,
            taxon_names,
        ),
    }
    identify_summary = {
        "sample_id": sample_id,
        "assembler": assembler,
        "contigs_with_hits": len(contig_rows),
        "hev_contig_count": len(supported_hev_hits),
        "draft_eligible_contig_count": len(draft_eligible_hev_hits),
        "discarded_ambiguous_contig_count": max(
            len(supported_hev_hits) - len(draft_eligible_hev_hits), 0
        ),
        "best_reference": best_reference,
        "best_reference_length_bp": max(
            (
                hit.target_length
                for hit in draft_eligible_hev_hits
                if hit.target_name == best_reference
            ),
            default=0,
        ),
        "strongest_bitscore": round(strongest_hev_bitscore, 2),
        "hev_span_bp": unique_blast_span(supported_hev_hits),
        "draft_eligible_hev_span_bp": unique_blast_span(draft_eligible_hev_hits),
        "status": identify_status,
    }

    pathlib.Path(summary_json).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    with pathlib.Path(summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Classifier",
                "Human contigs",
                "Human bases",
                "Rat contigs",
                "Rat bases",
                "Bacteria contigs",
                "Bacteria bases",
                "Archaea contigs",
                "Archaea bases",
                "Hepeviridae contigs",
                "Hepeviridae bases",
                "Other viruses contigs",
                "Other viruses bases",
                "Other viruses taxonomy",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                classifier,
                category_stats["human"].contig_count,
                category_stats["human"].base_count,
                category_stats["rat"].contig_count,
                category_stats["rat"].base_count,
                category_stats["bacteria"].contig_count,
                category_stats["bacteria"].base_count,
                category_stats["archaea"].contig_count,
                category_stats["archaea"].base_count,
                category_stats["hev_c1_family"].contig_count,
                category_stats["hev_c1_family"].base_count,
                category_stats["other_viruses"].contig_count,
                category_stats["other_viruses"].base_count,
                summary["other_viruses_taxonomy"],
            ]
        )

    pathlib.Path(identify_summary_json).write_text(
        json.dumps(identify_summary, indent=2) + "\n",
        encoding="utf-8",
    )
    with pathlib.Path(identify_summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Contigs with hits",
                "HEV contigs",
                "Draft-eligible contigs",
                "Discarded ambiguous contigs",
                "Best reference",
                "Best reference length bp",
                "Strongest bitscore",
                "HEV span bp",
                "Draft-eligible HEV span bp",
                "Status",
            ]
        )
        writer.writerow(
            [
                sample_id,
                assembler,
                identify_summary["contigs_with_hits"],
                identify_summary["hev_contig_count"],
                identify_summary["draft_eligible_contig_count"],
                identify_summary["discarded_ambiguous_contig_count"],
                identify_summary["best_reference"],
                identify_summary["best_reference_length_bp"],
                f"{identify_summary['strongest_bitscore']:.2f}",
                identify_summary["hev_span_bp"],
                identify_summary["draft_eligible_hev_span_bp"],
                identify_summary["status"],
            ]
        )

    with pathlib.Path(contig_hits_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "Contig",
                "Best reference",
                "Best identity (%)",
                "Best hit length",
                "Contig length",
                "Reference length",
                "Query start",
                "Query end",
                "Subject start",
                "Subject end",
                "Orientation",
                "Best bitscore",
                "Reference ambiguity ratio",
                "Qualifying references",
                "Draft eligible",
                "HEV supported",
            ]
        )
        writer.writerows(contig_rows)

    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    sample_id = str(arguments["<sample_id>"])
    assembler = str(arguments["<assembler>"])
    classifier = str(arguments["<classifier>"])
    classification_tsv = str(arguments["<classification_tsv>"])
    classification_report_tsv = str(arguments["<classification_report_tsv>"])
    db_path = str(arguments["<db_path>"])
    assembly_fasta = str(arguments["<assembly_fasta>"])
    rat_paf = str(arguments["<rat_paf>"])
    human_paf = str(arguments["<human_paf>"])
    hev_blast_tsv = str(arguments["<hev_blast_tsv>"])

    sys.exit(
        screen_assembly_contigs(
            sample_id=sample_id,
            assembler=assembler,
            classifier=classifier,
            classification_tsv=classification_tsv,
            classification_report_tsv=classification_report_tsv,
            db_path=db_path,
            assembly_fasta=assembly_fasta,
            rat_paf=rat_paf,
            human_paf=human_paf,
            hev_blast_tsv=hev_blast_tsv,
            hev_c1_taxid=str(arguments["--hev-c1-taxid"]),
            min_hev_hit_length=int(arguments["--min-hev-hit-length"]),
            min_hev_hit_identity=float(arguments["--min-hev-hit-identity"]),
            min_host_hit_length=int(arguments["--min-host-hit-length"]),
            min_host_hit_identity=float(arguments["--min-host-hit-identity"]),
            min_host_query_coverage=float(arguments["--min-host-query-coverage"]),
            ambiguity_bitscore_fraction=float(arguments["--ambiguity-bitscore-fraction"]),
            summary_json=require_option(arguments["--summary-json"], "--summary-json"),
            summary_tsv=require_option(arguments["--summary-tsv"], "--summary-tsv"),
            identify_summary_json=require_option(
                arguments["--identify-summary-json"],
                "--identify-summary-json",
            ),
            identify_summary_tsv=require_option(
                arguments["--identify-summary-tsv"],
                "--identify-summary-tsv",
            ),
            contig_hits_tsv=require_option(arguments["--contig-hits-tsv"], "--contig-hits-tsv"),
        )
    )
