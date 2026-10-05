#!/usr/bin/env python3
"""
Check which selected HEV-C1 reference genomes carry each cohort-shared substitution.

Method:
- reads the shared-variant table (from find_shared_variants.py), keeping
  substitution rows only; its majority annotation and other_annotations
  columns are carried over unchanged
- looks up each shared substitution in the sample-vs-C1 comparison table
  (from compare_orf_variants_to_c1_references.py), whose
  matching_c1_references column already lists every reference genome
  carrying that exact nucleotide change
- writes one Yes/No table per selected reference, a per-reference count
  summary, and an overall summary with a histogram of how many selected
  references match each shared substitution
- a "No" only means the reference lacks this exact ref>alt change, so each
  selected reference genome is also aligned to the variant-calling reference
  (same aligner as call_orf_variants.py) to report its actual base at the
  position and why it is not a match: same_change, original_base (the
  variant-calling reference's base), different_change (another A/C/G/T), or
  no_data (gap, N or IUPAC code)

Usage:
    compare_shared_variants_to_c1_references.py [options] --shared-variants PATH --comparison-tsv PATH --reference-accessions LIST --reference-fasta PATH --output-dir DIR <c1_fasta>...

Arguments:
    <c1_fasta>...                C1 reference genome FASTAs, named <accession>.fasta;
                                 must include every accession in --reference-accessions.

Options:
    --shared-variants PATH       Shared-variant table (from find_shared_variants.py).
    --comparison-tsv PATH        Sample-vs-C1 comparison table
                                 (from compare_orf_variants_to_c1_references.py).
    --reference-accessions LIST  Comma-separated C1 reference accessions to check.
    --reference-fasta PATH       Reference genome the variants were called against.
    --output-dir DIR             Write all output tables into this directory (required).
    -v --verbose                 Enable verbose logging.
    -q --quiet                   Suppress log output.
    -V --version                 Show the script version and exit.
    -h --help                    Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

from docopt import docopt
from loguru import logger

from call_orf_variants import align, read_fasta_single, ref_relative_map

VERSION = "0.2.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def base_status(base: str, ref: str, alt: str) -> str:
    if base == alt:
        return "same_change"
    if base == ref:
        return "original_base"
    if base in "ACGT":
        return "different_change"
    return "no_data"


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    refs = [a.strip() for a in args["--reference-accessions"].split(",") if a.strip()]
    if not refs:
        raise SystemExit("--reference-accessions is empty.")

    shared = [r for r in read_tsv(Path(args["--shared-variants"])) if r["type"] == "substitution"]

    fastas = {Path(p).name.removesuffix(".fasta"): Path(p) for p in args["<c1_fasta>"]}
    missing = [a for a in refs if a not in fastas]
    if missing:
        raise SystemExit(f"No <accession>.fasta given for: {', '.join(missing)}")
    reference = read_fasta_single(Path(args["--reference-fasta"]))
    # Each selected genome as a string indexed 1:1 by reference position
    # (insertions collapsed, deletions shown as "-").
    ref_coord_seq = {}
    for a in refs:
        _, ref_coord_seq[a] = ref_relative_map(*align(reference, read_fasta_single(fastas[a]).upper()))

    # The matching-reference set is identical for every sample row of the
    # same variant key, so the first row seen is kept.
    match: dict[tuple, set[str]] = {}
    for r in read_tsv(Path(args["--comparison-tsv"])):
        k = (r["gene"], r["chrom"], int(r["pos"]), r["ref"], r["alt"])
        match.setdefault(k, set(r["matching_c1_references"].split(",")) if r["matching_c1_references"] else set())

    def key(r: dict[str, str]) -> tuple:
        return (r["gene"], r["chrom"], int(r["pos"]), r["ref"], r["alt"])

    out_dir = Path(args["--output-dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    per_ref = {a: Counter() for a in refs}
    per_ref_status = {a: Counter() for a in refs}
    for a in refs:
        with (out_dir / f"shared_across_all_samples_vs_{a}.tsv").open("w", encoding="utf-8", newline="\n") as out:
            out.write(f"gene\tchrom\tpos\tref\talt\tConsequence\tamino_acid_change\tother_annotations\t"
                      f"in_{a}\tbase_in_{a}\tstatus_in_{a}\n")
            for r in shared:
                hit = a in match.get(key(r), set())
                if hit:
                    per_ref[a][r["Consequence"]] += 1
                base = ref_coord_seq[a][int(r["pos"]) - 1]
                status = base_status(base, r["ref"], r["alt"])
                per_ref_status[a][status] += 1
                out.write("\t".join([r["gene"], r["chrom"], r["pos"], r["ref"], r["alt"], r["Consequence"],
                                     r["amino_acid_change"], r["other_annotations"],
                                     "Yes" if hit else "No", base, status]) + "\n")

    n_matching = Counter(sum(a in match.get(key(r), set()) for a in refs) for r in shared)
    n = len(shared)
    n_samples = shared[0]["total_samples"] if shared else "0"

    with (out_dir / "per_reference_summary.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write(f"c1_reference_accession\tn_shared_mutations_matched\tsynonymous\tmissense\tnonsense\tstop_loss\tpct_of_{n}\t"
                  f"n_original_base\tn_different_change\tn_no_data\n")
        for a in refs:
            c = per_ref[a]
            s = per_ref_status[a]
            t = sum(c.values())
            out.write(f"{a}\t{t}\t{c['synonymous']}\t{c['missense']}\t{c['nonsense']}\t{c['stop_loss']}\t"
                      f"{round(100 * t / n, 1) if n else 0}\t"
                      f"{s['original_base']}\t{s['different_change']}\t{s['no_data']}\n")

    with (out_dir / "summary.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write(f"# {n} mutations shared by all {n_samples} samples, checked against {len(refs)} "
                  f"selected C1 references: {', '.join(refs)}\n\n")
        out.write("metric\tvalue\n")
        out.write(f"total_shared_mutations\t{n}\ntotal_references_checked\t{len(refs)}\n")
        out.write(f"mutations_present_in_ALL_selected_refs\t{n_matching[len(refs)]}\n"
                  f"mutations_present_in_NO_selected_ref\t{n_matching[0]}\n\n")
        out.write("n_refs_matching\tn_mutations\n")
        for i in range(len(refs), -1, -1):
            if i in n_matching or i == 0:
                out.write(f"{i}\t{n_matching[i]}\n")

    disagree = sum(1 for a in refs for r in shared
                   if (a in match.get(key(r), set()))
                   != (base_status(ref_coord_seq[a][int(r["pos"]) - 1], r["ref"], r["alt"]) == "same_change"))
    if disagree:
        logger.warning(f"{disagree} reference x mutation pairs where in_<ACC> and status_in_<ACC> disagree "
                       f"(e.g. the reference's codon was skipped as a no-call during variant calling)")
    logger.info(f"Checked {n} shared substitutions against {len(refs)} C1 references -> {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
