#!/usr/bin/env python3
"""
Project reference genes onto frame-restored consensuses and curate them for NCBI.

Runs miniprot (Li, Bioinformatics 2023) to align the curated reference proteins
to each consensus, then writes a submission-ready GFF3 in which every CDS carries
the correct reading frame and partial flags, and accessory ORFs that no longer
look like genuine genes are dropped:

- `codon_start` is taken from the miniprot CDS phase, so 5'-truncated ORFs that
  begin mid-codon are read in the right frame (the common cause of spurious
  internal stops at submission).
- A CDS is flagged 5'-partial (`partial_start`) when the alignment starts after
  reference residue 1, and 3'-partial (`partial_end`) when miniprot finds no
  terminal stop codon.
- Canonical, non-overlapping genes (ORF1/ORF2/ORF3) are always kept. Accessory
  ORFs that overlap ORF1 in another frame (ORF4/ORF5/ORF6) are kept only when
  they still look like real genes: start with Met, contain no internal stop
  codons, and retain amino-acid similarity to the reference above a threshold.
  Otherwise they are dropped, matching manual NCBI curation.

The emitted GFF3 is consumed by gff_to_ncbi_tbl.py to produce the `.tbl`.

Usage:
    curate_cds_annotations.py [options] --reference-proteins PATH --reference-features PATH <consensus_fasta>

Options:
    --reference-proteins PATH   Reference proteins FASTA (miniprot queries).
    --reference-features PATH   Reference features TSV (gene_name, orf_label, product, length_aa).
    --canonical-genes LIST      Always-kept gene IDs [default: D1R26_gp1,D1R26_gp4,D1R26_gp5].
    --min-accessory-identity F  Min aa identity to keep an accessory ORF [default: 0.5].
    --output-gff PATH           Curated GFF3 output (required).
    --curation-tsv PATH         Per-gene keep/drop decision table (required).
    --miniprot-bin PATH         miniprot executable [default: miniprot].
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
"""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AAS[i]
         for i, (a, b, c) in enumerate((a, b, c) for a in _BASES for b in _BASES for c in _BASES)}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    out, header, seq = [], None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                out.append((header, "".join(seq)))
            header, seq = line[1:].rstrip(), []
        else:
            seq.append(line.strip())
    if header is not None:
        out.append((header, "".join(seq)))
    return out


def translate(seq: str) -> str:
    return "".join(CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def load_features(path: Path) -> dict[str, dict]:
    feats = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            feats[row["gene_name"]] = {
                "orf": row["orf_label"], "product": row["product"],
                "length_aa": int(row["length_aa"]),
            }
    return feats


def miniprot_gff(miniprot_bin: str, seq: str, reference_proteins: Path) -> list[dict]:
    """Parse miniprot --gff into per-mRNA records (top rank per gene)."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as h:
        h.write(f">seq\n{seq}\n")
        tmp = h.name
    try:
        proc = subprocess.run([miniprot_bin, "--gff", tmp, str(reference_proteins)],
                              capture_output=True, text=True, check=True)
    finally:
        Path(tmp).unlink(missing_ok=True)

    mrnas: dict[str, dict] = {}
    for line in proc.stdout.splitlines():
        if line.startswith("#") or "\t" not in line:
            continue
        f = line.split("\t")
        if len(f) != 9:
            continue
        attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        if f[2] == "mRNA":
            target = attrs.get("Target", "").split()
            gene = target[0] if target else None
            mrnas[attrs["ID"]] = {
                "gene": gene, "strand": f[6],
                "aa_start": int(target[1]) if len(target) > 2 else 1,
                "aa_end": int(target[2]) if len(target) > 2 else 0,
                "identity": float(attrs.get("Identity", 0.0)),
                "cds": [], "has_stop": False,
            }
        elif f[2] == "CDS":
            mrnas[attrs["Parent"]]["cds"].append((int(f[3]), int(f[4]), f[7]))
        elif f[2] == "stop_codon":
            mrnas[attrs["Parent"]]["has_stop"] = True

    best: dict[str, dict] = {}
    for rec in mrnas.values():
        if not rec["cds"] or rec["gene"] is None:
            continue
        g = rec["gene"]
        if g not in best or rec["identity"] > best[g]["identity"]:
            best[g] = rec
    return best


def evaluate(seq: str, rec: dict, feat: dict) -> dict:
    cds = sorted(rec["cds"])
    start, end = cds[0][0], cds[-1][1]
    phase = int(cds[0][2]) if cds[0][2] in {"0", "1", "2"} else 0
    strand = rec["strand"]
    region = seq[start - 1 + phase:end] if strand == "+" else \
        seq[start - 1:end - phase].translate(COMP)[::-1]
    starts_met = translate(region)[:1] == "M"

    # A CDS is partial only when its missing terminal residues cannot fit in the
    # sequence flanking it -- i.e. the truncation runs off the contig edge. A gene
    # with room for its missing residues is not partial (it has, or should have,
    # its own start/stop within the contig).
    missing5 = rec["aa_start"] - 1
    missing3 = feat["length_aa"] - rec["aa_end"]
    space5 = (start - 1) if strand == "+" else (len(seq) - end)
    space3 = (len(seq) - end) if strand == "+" else (start - 1)
    partial_start = missing5 > 0 and space5 < missing5 * 3
    partial_end = (not rec["has_stop"]) and missing3 > 0 and space3 < missing3 * 3

    # A 5'-partial CDS must be annotated from the contig edge (position 1 on +,
    # the sequence end on -); codon_start carries the reading frame.
    tbl_start, tbl_end, codon_start = start, end, phase + 1
    if partial_start and strand == "+":
        codon_start, tbl_start = ((start - 1 + phase) % 3) + 1, 1
    elif partial_start and strand == "-":
        codon_start, tbl_end = ((len(seq) - end + phase) % 3) + 1, len(seq)

    # Translate exactly what will be submitted (edge-extended CDS in codon_start
    # frame) so the internal-stop count matches what NCBI will see.
    if strand == "+":
        tbl_region = seq[tbl_start - 1 + (codon_start - 1):tbl_end]
    else:
        tbl_region = seq[tbl_start - 1:tbl_end - (codon_start - 1)].translate(COMP)[::-1]
    prot = translate(tbl_region)

    return {
        "start": start, "end": end, "strand": strand,
        "tbl_start": tbl_start, "tbl_end": tbl_end, "codon_start": codon_start,
        "partial_start": partial_start, "partial_end": partial_end,
        "starts_met": starts_met,
        "internal_stops": prot[:-1].count("*"),
        "identity": rec["identity"],
    }


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    reference_proteins = Path(args["--reference-proteins"])
    feats = load_features(Path(args["--reference-features"]))
    canonical = {g.strip() for g in args["--canonical-genes"].split(",") if g.strip()}
    min_identity = float(args["--min-accessory-identity"])
    miniprot_bin = args["--miniprot-bin"]

    gff_lines = ["##gff-version 3"]
    decisions = []
    for header, seq in read_fasta(Path(args["<consensus_fasta>"])):
        sample = header.split()[0]
        recs = miniprot_gff(miniprot_bin, seq, reference_proteins)
        for gene, feat in feats.items():
            if gene not in recs:
                decisions.append({"sequence": sample, "gene": gene, "orf": feat["orf"],
                                  "verdict": "drop", "reason": "no_alignment"})
                continue
            ev = evaluate(seq, recs[gene], feat)
            partial = ev["partial_start"] or ev["partial_end"]
            if ev["internal_stops"] > 0:
                # The submitted CDS would not translate cleanly -- never emit it,
                # flag for review (a canonical gene here means manual attention).
                keep, reason = False, f"internal_stops={ev['internal_stops']}_review"
            elif gene in canonical:
                # Canonical genes are always submitted; a 5'-truncated ORF1 is a
                # legitimate partial CDS (annotated to the contig edge above).
                keep = True
                reason = "canonical" + (" partial" if partial else "")
            elif ev["identity"] < min_identity:
                keep, reason = False, f"identity={ev['identity']:.2f}<{min_identity}"
            elif partial or not ev["starts_met"]:
                # An accessory ORF without a complete start (and stop) is not a
                # confidently real gene -- do not annotate it.
                keep, reason = False, "partial_or_no_start"
            else:
                keep, reason = True, f"accessory_ok(id={ev['identity']:.2f})"

            decisions.append({"sequence": sample, "gene": gene, "orf": feat["orf"],
                              "verdict": "keep" if keep else "drop", "reason": reason})
            if not keep:
                logger.info(f"{sample} {gene}/{feat['orf']}: drop ({reason})")
                continue

            start, end, phase_gff = ev["tbl_start"], ev["tbl_end"], ev["codon_start"] - 1
            attrs = (f"ID={sample}_{gene};gene={gene};locus_tag={gene};"
                     f"product={feat['product']};note={feat['orf']};"
                     f"partial_start={'true' if ev['partial_start'] else 'false'};"
                     f"partial_end={'true' if ev['partial_end'] else 'false'}")
            gff_lines.append("\t".join([sample, "miniprot", "CDS", str(start),
                                        str(end), ".", ev["strand"],
                                        str(phase_gff), attrs]))

    Path(args["--output-gff"]).parent.mkdir(parents=True, exist_ok=True)
    Path(args["--output-gff"]).write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    cols = ["sequence", "gene", "orf", "verdict", "reason"]
    Path(args["--curation-tsv"]).parent.mkdir(parents=True, exist_ok=True)
    with Path(args["--curation-tsv"]).open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(cols) + "\n")
        for d in decisions:
            out.write("\t".join(str(d[k]) for k in cols) + "\n")

    kept = sum(1 for d in decisions if d["verdict"] == "keep")
    logger.info(f"Curated {kept} kept / {len(decisions) - kept} dropped features.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
