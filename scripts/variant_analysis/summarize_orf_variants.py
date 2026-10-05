#!/usr/bin/env python3
"""
Summarize the combined ORF variant/indel tables into one row per sample x ORF.

Collapses the per-substitution and per-indel detail tables (from
aggregate_orf_variants.py) into counts, so a reviewer can scan for unusual
samples (a nonsense mutation, an unexpectedly high missense count, a flagged
indel) without reading through every individual row.

n_codon_changes counts confirmed codon changes (synonymous + missense +
nonsense + stop_loss), so two changed bases in one codon count once; codons
containing an IUPAC ambiguity code are counted separately in n_ambiguous,
since their base change is unconfirmed. n_nucleotide_substitutions counts
every changed base with a definite A/C/G/T alt, including the extra bases of
a multi-base codon change ("@pos" rows) -- the same count as
samples_vs_c1_variants_summary.tsv.

Usage:
    summarize_orf_variants.py [options] --variants-tsv PATH --indels-tsv PATH --output-tsv PATH

Options:
    --variants-tsv PATH   Combined substitution table (from aggregate_orf_variants.py).
    --indels-tsv PATH     Combined indel table (from aggregate_orf_variants.py).
    --output-tsv PATH     Write the per-sample x per-ORF summary here (required).
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.2.0"

SUMMARY_COLS = [
    "run", "sample", "gene",
    "n_codon_changes", "n_nucleotide_substitutions", "n_synonymous", "n_missense", "n_nonsense", "n_stop_loss",
    "n_ambiguous", "n_indels", "n_insertions", "n_deletions", "n_indels_in_frame",
    "n_indels_flagged_large_gap", "n_indels_flagged_n_content",
]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    variant_rows = read_tsv(Path(args["--variants-tsv"]))
    indel_rows = read_tsv(Path(args["--indels-tsv"]))

    summary: dict[tuple[str, str], dict[str, object]] = {}

    def bucket(run: str, sample: str, gene: str) -> dict[str, object]:
        key = (sample, gene)
        if key not in summary:
            summary[key] = {
                "run": run, "sample": sample, "gene": gene,
                "n_codon_changes": 0, "n_nucleotide_substitutions": 0, "n_synonymous": 0, "n_missense": 0,
                "n_nonsense": 0, "n_stop_loss": 0, "n_ambiguous": 0,
                "n_indels": 0, "n_insertions": 0, "n_deletions": 0,
                "n_indels_in_frame": 0, "n_indels_flagged_large_gap": 0,
                "n_indels_flagged_n_content": 0,
            }
        return summary[key]

    # A sample x ORF pair with zero substitutions and zero indels would
    # otherwise never get a bucket, and an absent row is ambiguous: "nothing
    # to report" reads the same as "never processed." Pre-populate every
    # (run, sample) x gene combination actually seen anywhere in the data
    # (a gene missing from every sample's data would still be missing here,
    # but a sample missing from just one gene's data will not be).
    runs_samples = {(row["run"], row["sample"]) for row in variant_rows + indel_rows}
    genes = {row["gene"] for row in variant_rows + indel_rows}
    for run, sample in runs_samples:
        for gene in genes:
            bucket(run, sample, gene)

    for row in variant_rows:
        consequence = row["Consequence"]
        b = bucket(row["run"], row["sample"], row["gene"])
        if row["alt"] in ("A", "C", "G", "T"):
            b["n_nucleotide_substitutions"] += 1
        if consequence.startswith("@"):
            continue  # back-reference row: its codon is counted via its primary row
        if consequence == "ambiguous":
            b["n_ambiguous"] += 1
            continue  # base change unconfirmed: not a confirmed codon change
        b["n_codon_changes"] += 1
        if consequence == "synonymous":
            b["n_synonymous"] += 1
        elif consequence == "missense":
            b["n_missense"] += 1
        elif consequence == "nonsense":
            b["n_nonsense"] += 1
        elif consequence == "stop_loss":
            b["n_stop_loss"] += 1

    for row in indel_rows:
        b = bucket(row["run"], row["sample"], row["gene"])
        b["n_indels"] += 1
        if row["type"] == "insertion":
            b["n_insertions"] += 1
        elif row["type"] == "deletion":
            b["n_deletions"] += 1
        if row["in_frame"] == "True":
            b["n_indels_in_frame"] += 1
        note = row.get("note", "")
        if "large gap" in note:
            b["n_indels_flagged_large_gap"] += 1
        if "contains N" in note:
            b["n_indels_flagged_n_content"] += 1

    output_path = Path(args["--output-tsv"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(SUMMARY_COLS) + "\n")
        for key in sorted(summary):
            row = summary[key]
            out.write("\t".join(str(row[c]) for c in SUMMARY_COLS) + "\n")

    logger.info(f"Wrote {len(summary)} sample x ORF rows -> {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
