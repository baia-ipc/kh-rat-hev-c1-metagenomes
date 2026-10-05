#!/usr/bin/env python3
"""
Find the ORF substitutions and indels carried by EVERY sample in the cohort.

Method:
- reads the combined substitution and indel tables (from
  aggregate_orf_variants.py); "@pos" back-reference rows are skipped, since
  the compound codon change is already represented by its primary row
- groups substitutions by (gene, chrom, pos, ref, alt) and indels by
  (gene, chrom, ref_pos, type, length_nt)
- a variant is "shared" when the set of samples carrying it equals the full
  set of samples present in either table, so the sample count follows
  whatever samples passed QC upstream rather than being hardcoded
- samples can annotate the same shared variant differently (another change
  in the same codon alters dna_change and possibly amino_acid_change), so
  the reported annotation is the one carried by the most samples, ignoring
  "ambiguous" annotations (an IUPAC base elsewhere in the codon) unless no
  other exists; ties break on the annotation text so the result does not
  depend on input row order. other_annotations lists every other annotation
  with its samples: "<amino_acid_change> <dna_change>" when the amino acid
  differs, or just "<dna_change>" when only the DNA change differs

Usage:
    find_shared_variants.py [options] --variants-tsv PATH --indels-tsv PATH --output-tsv PATH --summary-tsv PATH

Options:
    --variants-tsv PATH   Combined substitution table (from aggregate_orf_variants.py).
    --indels-tsv PATH     Combined indel table (from aggregate_orf_variants.py).
    --output-tsv PATH     Write one row per shared substitution/indel here (required).
    --summary-tsv PATH    Write the per-gene x consequence count summary here (required).
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.3.0"

OUTPUT_COLS = [
    "type", "gene", "chrom", "pos", "ref", "alt", "Consequence", "gene_name",
    "amino_acid_change", "dna_change", "other_annotations", "n_samples_sharing", "total_samples",
]
SUMMARY_COLS = [
    "gene", "synonymous", "missense", "nonsense", "stop_loss", "total_substitutions",
    "insertions", "deletions", "total_indels",
]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pick_annotation(by_annotation: dict[tuple, set[str]], label,
                    is_ambiguous=lambda a: False) -> tuple[tuple, str]:
    """Return (majority annotation, "other annotations" text).

    The majority is chosen among non-ambiguous annotations when any exist;
    ties break on the annotation text so the choice is reproducible. Every
    other annotation is described by label(other, chosen) -- None means "same
    as chosen, do not list" -- and merged by that text as
    "<label> (<samples>)", "; "-separated."""
    def rank(a: tuple) -> tuple:
        return (-len(by_annotation[a]), a)

    candidates = [a for a in by_annotation if not is_ambiguous(a)] or list(by_annotation)
    chosen = min(candidates, key=rank)
    by_label: dict[str, set[str]] = defaultdict(set)
    for a, samples in by_annotation.items():
        text = label(a, chosen)
        if text is not None:
            by_label[text] |= samples
    others = [f"{lab} ({','.join(sorted(s))})"
              for lab, s in sorted(by_label.items(), key=lambda item: (-len(item[1]), item[0]))]
    return chosen, "; ".join(others)


def substitution_label(a: tuple, chosen: tuple) -> str | None:
    # a = (Consequence, gene_name, amino_acid_change, dna_change)
    if (a[2], a[3]) == (chosen[2], chosen[3]):
        return None
    if a[2] == chosen[2]:
        return a[3]  # same amino acid: only the DNA change differs
    return f"{a[2]} {a[3]}"


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    # variant key -> (Consequence, gene_name, amino_acid_change, dna_change) -> samples
    subs: dict[tuple, dict[tuple, set[str]]] = defaultdict(lambda: defaultdict(set))
    for r in read_tsv(Path(args["--variants-tsv"])):
        if r["Consequence"].startswith("@"):
            continue  # back-reference row: already represented by its primary row
        k = (r["gene"], r["chrom"], int(r["pos"]), r["ref"], r["alt"])
        subs[k][(r["Consequence"], r["gene_name"], r["amino_acid_change"], r["dna_change"])].add(r["sample"])

    # variant key -> (ref_allele, alt_allele) -> samples
    inds: dict[tuple, dict[tuple, set[str]]] = defaultdict(lambda: defaultdict(set))
    for r in read_tsv(Path(args["--indels-tsv"])):
        k = (r["gene"], r["chrom"], int(r["ref_pos"]), r["type"], int(r["length_nt"]))
        inds[k][(r["ref_allele"], r["alt_allele"])].add(r["sample"])

    def carriers(by_annotation: dict[tuple, set[str]]) -> set[str]:
        return set().union(*by_annotation.values())

    samples = sorted(set().union(*(carriers(v) for v in subs.values()),
                                 *(carriers(v) for v in inds.values())))
    n = len(samples)
    core_sub = sorted(k for k, v in subs.items() if len(carriers(v)) == n)
    core_ind = sorted(k for k, v in inds.items() if len(carriers(v)) == n)

    chosen_consequence: dict[tuple, str] = {}
    output_path = Path(args["--output-tsv"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(OUTPUT_COLS) + "\n")
        for k in core_sub:
            (consequence, gene_name, aa_change, dna_change), others = pick_annotation(
                subs[k], label=substitution_label, is_ambiguous=lambda a: a[0] == "ambiguous")
            chosen_consequence[k] = consequence
            out.write("\t".join([
                "substitution", k[0], k[1], str(k[2]), k[3], k[4], consequence,
                gene_name, aa_change, dna_change, others, str(n), str(n),
            ]) + "\n")
        for k in core_ind:
            (ref_allele, alt_allele), others = pick_annotation(
                inds[k], label=lambda a, chosen: None if a == chosen else f"{a[0]}>{a[1]}")
            out.write("\t".join([
                k[3], k[0], k[1], str(k[2]), ref_allele, alt_allele, "", "", "",
                f"len={k[4]}nt", others, str(n), str(n),
            ]) + "\n")

    per_gene: dict[str, Counter] = defaultdict(Counter)
    for k in core_sub:
        per_gene[k[0]][chosen_consequence[k]] += 1
    for k in core_ind:
        per_gene[k[0]][k[3] + "s"] += 1

    summary_path = Path(args["--summary-tsv"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write(f"# Mutations shared by ALL {n} samples ({', '.join(samples)})\n\n")
        out.write("\t".join(SUMMARY_COLS) + "\n")
        total: Counter = Counter()
        for gene in sorted(per_gene):
            c = per_gene[gene]
            row = [c["synonymous"], c["missense"], c["nonsense"], c["stop_loss"]]
            row += [sum(row), c["insertions"], c["deletions"], c["insertions"] + c["deletions"]]
            total.update(dict(enumerate(row)))
            out.write(gene + "\t" + "\t".join(map(str, row)) + "\n")
        out.write("TOTAL\t" + "\t".join(str(total[i]) for i in range(8)) + "\n")

    n_mixed = sum(1 for k in core_sub if len(subs[k]) > 1)
    logger.info(f"{n} samples: {len(core_sub)} shared substitutions ({n_mixed} annotated differently "
                f"across samples), {len(core_ind)} shared indels -> {output_path}, {summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
