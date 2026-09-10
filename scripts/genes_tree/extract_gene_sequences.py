#!/usr/bin/env python3
"""
Extract per-gene (ORF1/ORF2/ORF3) nucleotide sequences for the phylogeny taxa.

Sample coordinates come from the curated GFF3 written by the polishing and
annotation stage (miniprot projection onto the frame-restored consensus).
Reference coordinates come from the submitters' GenBank records, which annotate
ORF3 in the divergent C3/C4 genotypes where cross-genotype protein projection
cannot detect it. A reference whose record does not annotate a gene is left out
of that gene's FASTA rather than having coordinates inferred for it.

Sequences are taken from the combined FASTA that the genome tree was built from,
so the emitted taxon names match that tree and the gene trees stay comparable.

Every extracted CDS is translated as a check: a wrong strand, an off-by-one, or
a mishandled reading frame shows up immediately as internal stop codons.

Usage:
    extract_gene_sequences.py [options] <combined_fasta> <submission_dir> <reference_genbank>

Arguments:
    <combined_fasta>     Unaligned FASTA of all tree taxa (samples + references).
    <submission_dir>     Directory of per-sample `<sample>/<sample>.curated.gff`.
    <reference_genbank>  Multi-record GenBank file covering the references.

Options:
    -o --output-dir PATH     Directory for the gene FASTAs [default: .].
    -g --genes LIST          Comma-separated genes to extract [default: ORF1,ORF2,ORF3].
    -s --summary PATH        Write the per-taxon summary TSV to PATH.
    --keep-annotated-bounds  Keep GenBank starts that disagree with the canonical
                             gene start instead of reporting them as outliers.
    -v --verbose             Enable verbose logging.
    -q --quiet               Suppress log output.
    -V --version             Show the script version and exit.
    -h --help                Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import re
import sys

from Bio import SeqIO
from docopt import docopt
from loguru import logger

VERSION = "0.1.0"

# Product names submitters use for each gene. `hypothetical protein` is
# deliberately absent: ORF4/ORF5/ORF6 carry it too, so a generically named CDS
# is only resolved by its position relative to ORF2 (see resolve_orf3_by_position).
PRODUCT_SYNONYMS = {
    "ORF1": {"polyprotein", "non-structural polyprotein", "nonstructural polyprotein",
             "non structural polyprotein", "orf1", "orf1 protein"},
    "ORF2": {"capsid protein", "capsid", "orf2", "orf2 protein"},
    "ORF3": {"phosphoprotein", "orf3", "orf3 protein"},
}

# NC_038504.1 gene sizes, used only to flag outliers -- never to select features.
EXPECTED_NT = {"ORF1": 4911, "ORF2": 1935, "ORF3": 309}
SIZE_TOLERANCE = 0.25

# ORF3 begins just upstream of ORF2 and is short; both must hold before an
# otherwise unlabelled CDS is accepted as ORF3.
ORF3_UPSTREAM_RANGE = (1, 40)
ORF3_LENGTH_RANGE = (250, 400)

CODONS = {}
for _i, _aa in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    _b = "TCAG"
    CODONS["".join((_b[_i // 16], _b[_i // 4 % 4], _b[_i % 4]))] = _aa
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        return
    logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def translate(seq: str) -> str:
    return "".join(CODONS.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - 2, 3))


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def classify_by_label(feature) -> str | None:
    """Resolve a CDS to a gene from its /note, then its /product."""
    for note in feature.qualifiers.get("note", []):
        match = re.search(r"\bORF([123])\b", note)
        if match:
            return f"ORF{match.group(1)}"
    for product in feature.qualifiers.get("product", []):
        name = product.strip().lower()
        for gene, synonyms in PRODUCT_SYNONYMS.items():
            if name in synonyms:
                return gene
    return None


def resolve_orf3_by_position(unresolved, orf2_start):
    """Accept a generically named CDS as ORF3 on position and length alone.

    Submitters sometimes label ORF3 `hypothetical protein`, which is also used
    for the accessory ORFs, so the name cannot decide it. ORF3 is the only short
    CDS that starts immediately upstream of the capsid gene.
    """
    if orf2_start is None:
        return None
    for feature in unresolved:
        start = int(feature.location.start) + 1
        length = int(feature.location.end) - int(feature.location.start)
        gap = orf2_start - start
        if (ORF3_UPSTREAM_RANGE[0] <= gap <= ORF3_UPSTREAM_RANGE[1]
                and ORF3_LENGTH_RANGE[0] <= length <= ORF3_LENGTH_RANGE[1]):
            return feature
    return None


def genbank_coordinates(genbank_path: pathlib.Path) -> dict[str, dict[str, dict]]:
    """Map accession -> gene -> coordinate record, from submitter annotation."""
    coords: dict[str, dict[str, dict]] = {}
    for record in SeqIO.parse(genbank_path, "genbank"):
        accession = record.id.split(".")[0]
        found: dict[str, dict] = {}
        unresolved = []
        for feature in record.features:
            if feature.type != "CDS":
                continue
            gene = classify_by_label(feature)
            if gene is None:
                unresolved.append(feature)
            elif gene not in found:
                found[gene] = feature

        if "ORF3" not in found:
            orf2_start = (int(found["ORF2"].location.start) + 1) if "ORF2" in found else None
            recovered = resolve_orf3_by_position(unresolved, orf2_start)
            if recovered is not None:
                found["ORF3"] = recovered
                logger.debug(f"{accession}: ORF3 resolved by position, not by label.")

        coords[accession] = {
            gene: describe_genbank_feature(feature, len(record.seq))
            for gene, feature in found.items()
        }
        coords[accession]["_sequence"] = str(record.seq)
    return coords


def describe_genbank_feature(feature, seq_length: int) -> dict:
    location = feature.location
    codon_start = int(feature.qualifiers.get("codon_start", ["1"])[0])
    return {
        "start": int(location.start) + 1,
        "end": int(location.end),
        "strand": location.strand,
        "phase": codon_start - 1,
        # `<`/`>` in a GenBank location mean the feature runs past the sequence.
        "partial_start": str(location.start).startswith("<"),
        "partial_end": str(location.end).startswith(">"),
        "joined": len(location.parts) > 1,
        "source": "genbank",
        "seq_length": seq_length,
    }


def curated_gff_coordinates(submission_dir: pathlib.Path, sample: str) -> dict[str, dict]:
    """Read one sample's curated GFF3 into gene -> coordinate record."""
    gff = submission_dir / f"{sample}.metaspades" / f"{sample}.metaspades.curated.gff"
    if not gff.exists():
        logger.warning(f"{sample}: no curated GFF at {gff}")
        return {}

    found: dict[str, dict] = {}
    for line in gff.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9 or fields[2] != "CDS":
            continue
        attrs = dict(kv.split("=", 1) for kv in fields[8].split(";") if "=" in kv)
        gene = attrs.get("note")
        if gene not in EXPECTED_NT or gene in found:
            continue
        found[gene] = {
            "start": int(fields[3]),
            "end": int(fields[4]),
            "strand": -1 if fields[6] == "-" else 1,
            "phase": int(fields[7]) if fields[7] in {"0", "1", "2"} else 0,
            "partial_start": attrs.get("partial_start") == "true",
            "partial_end": attrs.get("partial_end") == "true",
            "joined": False,
            "source": "curated_gff",
        }
    return found


def extract(sequence: str, record: dict) -> tuple[str, str]:
    """Return the CDS span and its in-frame form."""
    span = sequence[record["start"] - 1:record["end"]]
    if record["strand"] == -1:
        span = revcomp(span)
    return span, span[record["phase"]:]


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    genes = [g.strip() for g in args["--genes"].split(",") if g.strip()]
    outdir = pathlib.Path(args["--output-dir"])
    outdir.mkdir(parents=True, exist_ok=True)
    submission_dir = pathlib.Path(args["<submission_dir>"])

    taxa = [(r.id, str(r.seq)) for r in SeqIO.parse(args["<combined_fasta>"], "fasta")]
    references = genbank_coordinates(pathlib.Path(args["<reference_genbank>"]))
    logger.info(f"Read {len(taxa)} taxa and {len(references)} GenBank records.")

    collected = {gene: [] for gene in genes}
    rows = []

    for taxon, sequence in taxa:
        accession = taxon.split("/")[0]
        is_sample = not taxon.startswith(tuple(references))

        if accession in references:
            coords = references[accession]
            # The coordinates are only meaningful against the annotated sequence.
            if coords["_sequence"].upper() != sequence.upper():
                logger.error(f"{taxon}: GenBank sequence differs from the tree sequence; skipped.")
                for gene in genes:
                    rows.append({"taxon": taxon, "gene": gene, "source": "genbank",
                                 "status": "excluded", "reason": "sequence_mismatch"})
                continue
        else:
            coords = curated_gff_coordinates(submission_dir, accession)

        for gene in genes:
            record = coords.get(gene)
            if record is None:
                rows.append({"taxon": taxon, "gene": gene,
                             "source": "genbank" if not is_sample else "curated_gff",
                             "status": "excluded", "reason": "not_annotated"})
                continue
            if record["joined"]:
                rows.append({"taxon": taxon, "gene": gene, "source": record["source"],
                             "status": "excluded", "reason": "compound_location"})
                continue

            span, in_frame = extract(sequence, record)
            protein = translate(in_frame[:len(in_frame) - len(in_frame) % 3])
            internal_stops = protein.rstrip("*").count("*")

            notes = []
            if record["partial_start"]:
                notes.append("5'partial")
            if record["partial_end"]:
                notes.append("3'partial")
            if record["strand"] == -1:
                notes.append("minus_strand")
            expected = EXPECTED_NT[gene]
            if abs(len(span) - expected) > expected * SIZE_TOLERANCE:
                notes.append("size_outlier")
            if internal_stops:
                notes.append(f"internal_stops={internal_stops}")

            header = f"{taxon} {gene} {record['start']}-{record['end']}"
            if notes:
                header += " " + ";".join(notes)
            collected[gene].append((header, span, in_frame))

            rows.append({"taxon": taxon, "gene": gene, "source": record["source"],
                         "status": "included",
                         "reason": ";".join(notes) if notes else "ok",
                         "start": record["start"], "end": record["end"],
                         "nt_length": len(span), "aa_length": len(protein),
                         "internal_stops": internal_stops})

    for gene in genes:
        entries = collected[gene]
        span_path = outdir / f"{gene.lower()}.fasta"
        frame_path = outdir / f"{gene.lower()}.inframe.fasta"
        span_path.write_text("".join(f">{h}\n{s}\n" for h, s, _ in entries), encoding="utf-8")
        frame_path.write_text("".join(f">{h}\n{f}\n" for h, _, f in entries), encoding="utf-8")
        flagged = sum(1 for r in rows
                      if r["gene"] == gene and r["status"] == "included" and r["reason"] != "ok")
        excluded = [r["taxon"] for r in rows if r["gene"] == gene and r["status"] == "excluded"]
        logger.info(f"{gene}: {len(entries)} taxa written ({flagged} flagged), "
                    f"{len(excluded)} excluded.")
        for taxon in excluded:
            logger.info(f"  excluded {taxon}")

    if args["--summary"]:
        columns = ["taxon", "gene", "source", "status", "reason", "start", "end",
                   "nt_length", "aa_length", "internal_stops"]
        summary = pathlib.Path(args["--summary"])
        summary.parent.mkdir(parents=True, exist_ok=True)
        with summary.open("w", encoding="utf-8", newline="\n") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                    extrasaction="ignore", restval="")
            writer.writeheader()
            writer.writerows(rows)
        logger.info(f"Wrote {summary}")

    stops = [r for r in rows if r["status"] == "included" and r.get("internal_stops")]
    if stops:
        logger.warning(f"{len(stops)} extracted CDS contain internal stop codons.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
