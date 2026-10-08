#!/usr/bin/env python3
"""
Real-base pairwise identity matrix from a multiple sequence alignment, plus a
ranked copy ordered for reading against the phylogenetic tree.

Identity for each pair = identical sites / compared sites * 100, where a site is
compared only if BOTH sequences have an unambiguous base (A/C/G/T) there. Gaps
and ambiguity codes (N, R, Y, ...) are excluded pairwise and are not counted as
differences, so a partial genome is not penalised for the region it lacks.

A sequence is a reference when its accession (header text before the first `/`)
is in the tree reference metadata; every other sequence is a sample.

Outputs (<prefix> = --prefix):
    <prefix>_realbases.tsv                 square identity matrix (%), alignment order, blank diagonal
    <prefix>_realbases_shared_sites.tsv    number of compared sites per pair
    <prefix>_realbases_ranked.tsv          same values reordered: samples in tree tip order,
                                           then references by mean identity to the samples
    <prefix>_realbases_ranked_summary.tsv  per reference: rank, mean/min/max identity to the
                                           samples, closest sample

Usage:
    pairwise_identity_realbases.py [options] <aligned_fasta> <tree> <tree_ref_metadata>

Arguments:
    <aligned_fasta>      Aligned FASTA of the sequences to compare.
    <tree>               Newick tree; the samples are ordered by its tips.
    <tree_ref_metadata>  Tree reference TSV with an `accession` column.

Options:
    -p --prefix PATH  Output path prefix [default: pairwise_identity].
    -v --verbose      Enable verbose logging.
    -q --quiet        Suppress log output.
    -V --version      Show the script version and exit.
    -h --help         Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import re
import sys
from itertools import combinations

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        return
    logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_fasta(path: pathlib.Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif name is not None:
            seqs[name] += line.upper()
    return seqs


def identity(x: str, y: str) -> tuple[int, int]:
    """Matches and compared sites over the columns where both have A/C/G/T."""
    m = t = 0
    for p, q in zip(x, y):
        if p in "ACGT" and q in "ACGT":
            t += 1
            m += p == q
    return m, t


def key(label: str) -> str:
    return label.split("/")[0]


def write_matrix(path: pathlib.Path, order: list[str], cell) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([""] + order)
        for a in order:
            writer.writerow([a] + ["" if a == b else cell(a, b) for b in order])
    logger.info(f"Wrote {path}")


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    seqs = read_fasta(pathlib.Path(args["<aligned_fasta>"]))
    labels = list(seqs)
    with open(args["<tree_ref_metadata>"], encoding="utf-8", newline="") as handle:
        reference_accessions = {row["accession"] for row in csv.DictReader(handle, delimiter="\t")}
    prefix = args["--prefix"]
    pathlib.Path(prefix).parent.mkdir(parents=True, exist_ok=True)

    M: dict[tuple[str, str], float] = {}
    T: dict[tuple[str, str], int] = {}
    for a, b in combinations(labels, 2):
        m, t = identity(seqs[a], seqs[b])
        if t == 0:
            logger.error(f"{a} and {b} share no comparable sites.")
            return 1
        M[a, b] = M[b, a] = 100 * m / t
        T[a, b] = T[b, a] = t

    write_matrix(pathlib.Path(f"{prefix}_realbases.tsv"), labels, lambda a, b: f"{M[a, b]:.1f}")
    write_matrix(pathlib.Path(f"{prefix}_realbases_shared_sites.tsv"), labels, lambda a, b: T[a, b])

    # Ranked copy. Samples follow the tips as written in the newick; references
    # follow their mean identity to the samples. Ranking uses the 1-decimal values
    # written to the matrix, which decides ties between references.
    M = {k: round(v, 1) for k, v in M.items()}
    tips = [key(t) for t in re.findall(r"[(,]([^(),:]+):", pathlib.Path(args["<tree>"]).read_text())]
    samples = [l for l in labels if key(l) not in reference_accessions]
    references = [l for l in labels if key(l) in reference_accessions]
    missing = [s for s in samples if key(s) not in tips]
    if missing:
        logger.error(f"Samples absent from the tree: {', '.join(missing)}")
        return 1
    samples.sort(key=lambda l: tips.index(key(l)))
    mean = lambda ref: sum(M[ref, s] for s in samples) / len(samples)
    references.sort(key=mean, reverse=True)
    write_matrix(pathlib.Path(f"{prefix}_realbases_ranked.tsv"), samples + references,
                 lambda a, b: f"{M[a, b]:.1f}")

    summary = pathlib.Path(f"{prefix}_realbases_ranked_summary.tsv")
    with summary.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Rank", "Reference", "Mean identity to HAR samples (%)", "Min (%)", "Max (%)",
                         "Closest HAR sample"])
        for i, ref in enumerate(references, 1):
            v = {s: M[ref, s] for s in samples}
            best = max(v, key=v.get)
            writer.writerow([i, ref, f"{mean(ref):.1f}", f"{min(v.values()):.1f}", f"{max(v.values()):.1f}",
                             key(best)])
    logger.info(f"Wrote {summary}")

    vals = [M[a, b] for a, b in combinations(labels, 2)]
    logger.info(f"{len(labels)} sequences ({len(samples)} samples, {len(references)} references); "
                f"identity {min(vals):.1f}-{max(vals):.1f}%; compared sites {min(T.values())}-{max(T.values())}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
