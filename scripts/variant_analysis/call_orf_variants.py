#!/usr/bin/env python3
"""
Call ORF-level nucleotide substitutions and indels for one sample against the
HEV-C1 reference genome.

Method:
- global-aligns the sample's consensus genome to the reference genome with
  Biopython's PairwiseAligner (affine gaps, tuned to keep a large deletion as
  one gap rather than fragmenting it into many small ones)
- walks the alignment codon-by-codon within each canonical ORF (read from the
  reference features TSV) to call nucleotide substitutions, classifying each
  as synonymous/missense/nonsense/stop_loss; a codon with more than one
  changed base emits one row for the combined event and a back-reference row
  for the other position(s) (matching bcftools csq's "@pos" convention), so a
  compound codon change is never double-counted as separate amino-acid events
- separately walks the same alignment for indels overlapping a canonical ORF,
  flagging large gaps (likely assembly/coverage artifacts, not a confirmed
  short indel) and any indel sequence containing N (a frame-restoration
  placeholder base, not confirmed sequence) rather than silently dropping or
  mis-reporting them
- sample positions called N (depth-masked, low confidence) are treated as
  no-calls, not substitutions
- a codon containing an IUPAC ambiguity code (R, Y, S, W, K, M, B, D, H, V;
  written by the polisher where reads disagree) is classified "ambiguous"
  rather than missense, since the base change itself is unconfirmed (often
  one of the possible bases is the reference base). Its amino acid is
  reported when every possible codon translates to the same one (e.g. CTY
  is L either way), and as X otherwise

Usage:
    call_orf_variants.py [options] --reference-fasta PATH --reference-features PATH --sample-fasta PATH --sample-id ID --output-variants PATH --output-indels PATH

Options:
    --reference-fasta PATH      Reference genome FASTA (single sequence).
    --reference-features PATH   Reference features TSV (gene_name, orf_label,
                                product, accession, start, end, strand, length_aa).
    --canonical-orfs LIST       Comma-separated orf_label values to call
                                variants for [default: ORF1,ORF2,ORF3].
    --sample-fasta PATH         Sample consensus FASTA (single sequence).
    --sample-id ID              Sample identifier for output rows.
    --run-id ID                 Run identifier for output rows [default: unknown_run].
    --large-gap-threshold INT   Indels longer than this many nt are flagged as
                                likely assembly/coverage artifacts rather than
                                confirmed short indels [default: 30].
    --output-variants PATH      Substitution table TSV output (required).
    --output-indels PATH        Indel table TSV output (required).
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from Bio import Align
from docopt import docopt
from loguru import logger

VERSION = "0.2.0"

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AAS[i]
         for i, (a, b, c) in enumerate((a, b, c) for a in _BASES for b in _BASES for c in _BASES)}
IUPAC_BASES = {"R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
               "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG"}
IUPAC_AMBIGUOUS = set(IUPAC_BASES)


def translate_ambiguous(codon: str) -> str:
    """Amino acid shared by every codon the IUPAC codes can stand for, else X."""
    aas = {CODON.get(a + b + c, "X")
           for a in IUPAC_BASES.get(codon[0], codon[0])
           for b in IUPAC_BASES.get(codon[1], codon[1])
           for c in IUPAC_BASES.get(codon[2], codon[2])}
    return aas.pop() if len(aas) == 1 else "X"

VARIANT_COLS = ["run", "sample", "gene", "chrom", "pos", "ref", "alt", "Consequence",
                 "gene_name", "transcript", "biotype", "strand",
                 "amino_acid_change", "dna_change"]
INDEL_COLS = ["run", "sample", "gene", "chrom", "type", "ref_pos", "length_nt",
              "in_frame", "ref_allele", "alt_allele", "note"]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_fasta_single(path: Path) -> str:
    seq = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(">"):
            seq.append(line.strip())
    return "".join(seq)


def load_orfs(path: Path, canonical_orfs: set[str]) -> list[dict]:
    orfs = []
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["orf_label"] not in canonical_orfs:
                continue
            orfs.append({
                "orf_label": row["orf_label"], "gene_name": row["gene_name"],
                "product": row["product"], "start": int(row["start"]),
                "end": int(row["end"]), "strand": row["strand"],
            })
    orfs.sort(key=lambda o: o["start"])
    missing = canonical_orfs - {o["orf_label"] for o in orfs}
    if missing:
        raise SystemExit(f"Canonical ORF(s) not found in reference features: {sorted(missing)}")
    return orfs


def align(ref: str, sample: str) -> tuple[str, str]:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = aligner.align(ref, sample)[0]
    return str(aln[0]), str(aln[1])


def ref_relative_map(aligned_ref: str, aligned_qry: str) -> tuple[str, str]:
    """Collapse insertion columns (aligned_ref == '-') so both strings are
    indexed 1:1 by reference position; deletions remain visible as '-' in the
    query string at their reference position."""
    ref_seq, qry_seq = [], []
    for r, q in zip(aligned_ref, aligned_qry):
        if r == "-":
            continue
        ref_seq.append(r)
        qry_seq.append(q)
    return "".join(ref_seq), "".join(qry_seq)


def call_substitutions(run_id: str, sample_id: str, orfs: list[dict],
                        ref_seq: str, qry_seq: str, chrom: str) -> list[dict]:
    rows = []
    for orf in orfs:
        start, end = orf["start"], orf["end"]
        ref_cds = ref_seq[start - 1:end]
        qry_cds = qry_seq[start - 1:end]
        n_codons = len(ref_cds) // 3
        for codon_i in range(n_codons):
            i = codon_i * 3
            ref_codon = ref_cds[i:i + 3]
            qry_codon = qry_cds[i:i + 3]
            if "-" in qry_codon or "N" in qry_codon:
                continue  # no-call: missing data or depth-masked, not a variant
            if ref_codon == qry_codon:
                continue

            ref_aa = CODON.get(ref_codon, "X")
            qry_aa = CODON.get(qry_codon) or translate_ambiguous(qry_codon)
            aa_pos = codon_i + 1
            ref_pos_of_codon = start + i

            diffs = [offset for offset in range(3) if ref_codon[offset] != qry_codon[offset]]
            if IUPAC_AMBIGUOUS.intersection(qry_codon):
                consequence = "ambiguous"  # mixed-read site: base change uncertain
            elif ref_aa == qry_aa:
                consequence = "synonymous"
            elif qry_aa == "*":
                consequence = "nonsense"
            elif ref_aa == "*":
                consequence = "stop_loss"
            else:
                consequence = "missense"

            # A codon with >1 changed base is one amino-acid event, not several.
            # One row carries the combined dna_change/amino_acid_change; the
            # rest back-reference it via "@pos" (matches bcftools csq's
            # convention for a compound codon change) so it is never
            # double-counted downstream.
            primary_offset = diffs[0]
            primary_pos = ref_pos_of_codon + primary_offset
            dna_change = "+".join(
                f"{ref_pos_of_codon + o}{ref_codon[o]}>{qry_codon[o]}" for o in diffs
            )
            rows.append({
                "run": run_id, "sample": sample_id, "gene": orf["orf_label"],
                "chrom": chrom, "pos": primary_pos,
                "ref": ref_codon[primary_offset], "alt": qry_codon[primary_offset],
                "Consequence": consequence,
                "gene_name": orf["gene_name"],
                "transcript": f"HEVC1_{orf['orf_label']}.mRNA",
                "biotype": "protein_coding", "strand": orf["strand"],
                "amino_acid_change": f"{aa_pos}{ref_aa}>{aa_pos}{qry_aa}",
                "dna_change": dna_change,
            })
            for offset in diffs[1:]:
                ref_pos = ref_pos_of_codon + offset
                rows.append({
                    "run": run_id, "sample": sample_id, "gene": orf["orf_label"],
                    "chrom": chrom, "pos": ref_pos,
                    "ref": ref_codon[offset], "alt": qry_codon[offset],
                    "Consequence": f"@{primary_pos}",
                    "gene_name": "", "transcript": "", "biotype": "", "strand": "",
                    "amino_acid_change": "", "dna_change": "",
                })
    return rows


def orf_for_positions(orfs: list[dict], positions) -> str | None:
    for orf in orfs:
        if any(orf["start"] <= p <= orf["end"] for p in positions):
            return orf["orf_label"]
    return None


def call_indels(run_id: str, sample_id: str, orfs: list[dict],
                 aligned_ref: str, aligned_qry: str, chrom: str,
                 large_gap_threshold: int) -> list[dict]:
    rows = []
    ref_pos = 0  # 1-based position of the last consumed reference base
    i = 0
    n = len(aligned_ref)
    while i < n:
        if aligned_ref[i] == "-":
            # Insertion: bases present in the sample but not in the reference.
            start = i
            while i < n and aligned_ref[i] == "-":
                i += 1
            inserted = aligned_qry[start:i]
            length_nt = len(inserted)
            orf = orf_for_positions(orfs, [ref_pos, ref_pos + 1])
            if orf:
                notes = []
                if length_nt > large_gap_threshold:
                    notes.append(f"large gap ({length_nt}nt) - likely assembly/coverage "
                                 f"artifact, not a confirmed short indel")
                if "N" in inserted:
                    notes.append(f"contains N ({inserted.count('N')}/{length_nt}) - "
                                 f"placeholder base(s) from frame-restoration, not "
                                 f"confirmed sequence")
                rows.append({
                    "run": run_id, "sample": sample_id, "gene": orf, "chrom": chrom,
                    "type": "insertion", "ref_pos": ref_pos, "length_nt": length_nt,
                    "in_frame": length_nt % 3 == 0,
                    "ref_allele": "", "alt_allele": inserted, "note": "; ".join(notes),
                })
            continue
        if aligned_qry[i] == "-":
            # Deletion: reference bases missing from the sample.
            start_ref_pos = ref_pos + 1
            deleted = []
            while i < n and aligned_qry[i] == "-":
                ref_pos += 1
                deleted.append(aligned_ref[i])
                i += 1
            deleted = "".join(deleted)
            length_nt = len(deleted)
            orf = orf_for_positions(orfs, range(start_ref_pos, start_ref_pos + length_nt))
            if orf:
                note = (f"large gap ({length_nt}nt) - likely assembly/coverage artifact, "
                        f"not a confirmed short indel") if length_nt > large_gap_threshold else ""
                rows.append({
                    "run": run_id, "sample": sample_id, "gene": orf, "chrom": chrom,
                    "type": "deletion", "ref_pos": start_ref_pos, "length_nt": length_nt,
                    "in_frame": length_nt % 3 == 0,
                    "ref_allele": deleted, "alt_allele": "", "note": note,
                })
            continue
        ref_pos += 1
        i += 1
    return rows


def write_tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(cols) + "\n")
        for row in rows:
            out.write("\t".join(str(row[c]) for c in cols) + "\n")


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    canonical_orfs = {o.strip() for o in args["--canonical-orfs"].split(",") if o.strip()}
    orfs = load_orfs(Path(args["--reference-features"]), canonical_orfs)

    ref_fasta = Path(args["--reference-fasta"])
    ref = read_fasta_single(ref_fasta)
    chrom = ref_fasta.stem
    sample_id = args["--sample-id"]
    run_id = args["--run-id"]
    large_gap_threshold = int(args["--large-gap-threshold"])

    sample = read_fasta_single(Path(args["--sample-fasta"]))
    logger.info(f"Aligning {sample_id} ({len(sample)} bp) against {chrom} ({len(ref)} bp)")
    aligned_ref, aligned_qry = align(ref, sample)
    ref_seq, qry_seq = ref_relative_map(aligned_ref, aligned_qry)

    variant_rows = call_substitutions(run_id, sample_id, orfs, ref_seq, qry_seq, chrom)
    indel_rows = call_indels(run_id, sample_id, orfs, aligned_ref, aligned_qry, chrom,
                              large_gap_threshold)

    write_tsv(Path(args["--output-variants"]), VARIANT_COLS, variant_rows)
    write_tsv(Path(args["--output-indels"]), INDEL_COLS, indel_rows)

    n_primary = sum(1 for r in variant_rows if not str(r["Consequence"]).startswith("@"))
    logger.info(f"{sample_id}: {n_primary} substitutions, {len(indel_rows)} indels "
                f"across {len(orfs)} ORFs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
