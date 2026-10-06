#!/usr/bin/env python3
"""
Compare each cohort-shared missense substitution at the amino-acid level
against selected HEV-C1 reference genomes.

Method:
- reads the shared-variant table (from find_shared_variants.py), keeping
  substitution rows whose Consequence is missense; the amino-acid question is
  vacuous for synonymous rows, so they are dropped
- takes the codon number and the reference/cohort amino acids from the
  amino_acid_change column, and derives the codon's genome position from the
  ORF start in the reference feature table
- aligns each selected reference genome to the variant-calling reference
  (same aligner as call_orf_variants.py), takes the three bases at that codon
  and translates them
- a nucleotide-level "No" in the sister comparison does not mean the amino
  acid differs: a different codon change can yield the same residue, so the
  comparison here is made on the translated residue, not on the base
- a codon containing a gap or N is reported as missing rather than scored.
  call_orf_variants.py skips such codons silently, so their absence from the
  per-reference call tables cannot be read as "matches the reference"

Usage:
    compare_shared_aa_to_c1_references.py [options] --shared-variants PATH --reference-accessions LIST --reference-fasta PATH --reference-features PATH --output-dir DIR <c1_fasta>...

Arguments:
    <c1_fasta>...                C1 reference genome FASTAs, named <accession>.fasta;
                                 must include every accession in --reference-accessions.

Options:
    --shared-variants PATH       Shared-variant table (from find_shared_variants.py).
    --reference-accessions LIST  Comma-separated C1 reference accessions to check.
    --reference-fasta PATH       Reference genome the variants were called against.
    --reference-features PATH    Reference feature table giving each ORF's start.
    --output-dir DIR             Write the output table into this directory (required).
    -v --verbose                 Enable verbose logging.
    -q --quiet                   Suppress log output.
    -V --version                 Show the script version and exit.
    -h --help                    Show this help message and exit.
"""

from __future__ import annotations

import csv
import re
import sys
from collections import Counter
from pathlib import Path

from docopt import docopt
from loguru import logger

from call_orf_variants import (CODON, IUPAC_AMBIGUOUS, align, read_fasta_single,
                               ref_relative_map, translate_ambiguous)

VERSION = "0.1.0"

AA_CHANGE_RE = re.compile(r"^(\d+)([A-Z*])>(\d+)([A-Z*])$")

OUTPUT_COLS = ["gene", "genome_pos", "codon_number", "ref_codon", "ref_aa", "cambodian_aa",
               "comparator", "comparator_codon", "comparator_aa", "matches_cambodian_aa"]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_orf_starts(path: Path) -> dict[str, int]:
    """ORF label -> CDS start, from the reference feature table."""
    return {r["orf_label"]: int(r["start"]) for r in read_tsv(path) if r["orf_label"].startswith("ORF")}


def translate_codon(codon: str) -> tuple[str, str]:
    """(amino acid, state) for one codon taken from a comparator genome.

    state is "missing" when the codon has a gap or N (call_orf_variants.py
    skips these, so they must not be read as matching the reference),
    "ambiguous" when an IUPAC code leaves the residue undetermined, else "ok".
    """
    if len(codon) < 3 or "-" in codon or "N" in codon:
        return "missing", "missing"
    if IUPAC_AMBIGUOUS.intersection(codon):
        return translate_ambiguous(codon), "ambiguous"
    return CODON.get(codon, "X"), "ok"


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    refs = [a.strip() for a in args["--reference-accessions"].split(",") if a.strip()]
    if not refs:
        raise SystemExit("--reference-accessions is empty.")

    orf_start = load_orf_starts(Path(args["--reference-features"]))
    reference = read_fasta_single(Path(args["--reference-fasta"])).upper()

    shared = [r for r in read_tsv(Path(args["--shared-variants"]))
              if r["type"] == "substitution" and r["Consequence"] == "missense"]
    if not shared:
        logger.warning("No shared missense substitutions found; writing an empty table.")

    fastas = {Path(p).name.removesuffix(".fasta"): Path(p) for p in args["<c1_fasta>"]}
    missing = [a for a in refs if a not in fastas]
    if missing:
        raise SystemExit(f"No <accession>.fasta given for: {', '.join(missing)}")

    # Each selected genome as a string indexed 1:1 by reference position
    # (insertions collapsed, deletions shown as "-"), same as the sister
    # nucleotide comparison; the codon is sliced straight out of this.
    ref_coord_seq = {}
    for a in refs:
        _, ref_coord_seq[a] = ref_relative_map(*align(reference, read_fasta_single(fastas[a]).upper()))

    # Resolve every shared row to a codon before touching the comparators, so
    # a coordinate problem fails here naming the row rather than silently
    # producing a plausible table.
    targets = []
    for r in shared:
        m = AA_CHANGE_RE.match(r["amino_acid_change"] or "")
        if not m:
            raise SystemExit(f"Could not parse amino_acid_change {r['amino_acid_change']!r} "
                             f"for {r['gene']} pos {r['pos']}.")
        codon_no, ref_aa, cohort_aa = int(m.group(1)), m.group(2), m.group(4)
        if r["gene"] not in orf_start:
            raise SystemExit(f"No ORF start for gene {r['gene']!r} in --reference-features.")
        start = orf_start[r["gene"]] + (codon_no - 1) * 3
        # pos is the changed nucleotide, which may be any of the codon's three
        # bases, so it is checked for containment rather than equality.
        pos = int(r["pos"])
        if not start <= pos <= start + 2:
            raise SystemExit(f"{r['gene']} codon {codon_no} spans {start}-{start + 2} but the "
                             f"shared table reports pos {pos}; ORF starts may be out of step.")
        ref_codon = reference[start - 1:start + 2]
        if CODON.get(ref_codon) != ref_aa:
            raise SystemExit(f"{r['gene']} codon {codon_no} is {ref_codon} ({CODON.get(ref_codon)}) in the "
                             f"reference but the shared table reports {ref_aa}.")
        targets.append((r["gene"], pos, codon_no, ref_codon, ref_aa, cohort_aa))
    logger.debug(f"Resolved {len(targets)} shared missense codons against the reference.")

    out_dir = Path(args["--output-dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "shared_missense_aa_long.tsv"

    tally = Counter()
    per_ref = {a: Counter() for a in refs}
    with out_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(OUTPUT_COLS) + "\n")
        # Comparator-major: every substitution for one accession, then the
        # next, so one genome's rows stay together for reading and filtering.
        for a in refs:
            for gene, pos, codon_no, ref_codon, ref_aa, cohort_aa in targets:
                start = orf_start[gene] + (codon_no - 1) * 3
                codon = ref_coord_seq[a][start - 1:start + 2]
                aa, state = translate_codon(codon)
                if state == "missing":
                    verdict = "MISSING"
                elif state == "ambiguous":
                    verdict = "AMBIGUOUS"
                else:
                    verdict = "YES" if aa == cohort_aa else "no"
                tally[verdict] += 1
                per_ref[a][verdict] += 1
                out.write("\t".join([gene, str(pos), str(codon_no), ref_codon, ref_aa, cohort_aa,
                                     a, codon, aa, verdict]) + "\n")

    shared_with = sorted(a for a in refs if per_ref[a]["YES"])
    logger.info(f"Checked {len(targets)} shared missense substitutions against {len(refs)} "
                f"C1 references -> {out_path}")
    logger.info(f"{tally['YES']} comparator x substitution pairs share the cohort amino acid, "
                f"{tally['no']} differ, {tally['MISSING']} missing, {tally['AMBIGUOUS']} ambiguous.")
    if shared_with:
        logger.info("References sharing at least one cohort amino acid: "
                    + ", ".join(f"{a} ({per_ref[a]['YES']})" for a in shared_with))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
