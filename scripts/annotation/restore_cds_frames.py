#!/usr/bin/env python3
"""
Restore reading frames in a consensus so its CDS regions translate cleanly.

GenBank rejects consensus genomes whose annotated CDS translate with internal
stop codons. For these rat-HEV consensuses there are two distinct causes:

1. Frameshift indels inside a CDS. metaSPAdes occasionally drops a base
   (typically in a homopolymer), shifting the frame and producing a run of
   downstream stops. A read-based polisher does not flag these because the reads
   agree with the assembled base count, but they break translation.

2. A 5'-partial CDS read in the wrong frame. That is an annotation matter
   (codon_start + partial marker) handled in the feature-table step, not here.

This script addresses (1) with an established, citable method. For each
protected (canonical, non-overlapping) gene it:
  - locates the gene in the consensus with miniprot (Li, Bioinformatics 2023),
  - codon-aware aligns the consensus CDS against the reference CDS with MACSE
    (Ranwez et al., Mol Biol Evol 2018), which marks each frameshift position
    with "!",
  - restores the frame by inserting N at every "!" (an ambiguous base honestly
    flagging the indel the data cannot resolve), and splices the corrected CDS
    back into the genome.

Edits are confined to the protected CDS; accessory ORFs that overlap a corrected
gene in another frame are evaluated separately by the curation step.

Leading and trailing N runs are then trimmed from the final sequence (NCBI
disallows terminal Ns). Because trimming happens before annotation, feature
coordinates and the codon_start of a 5'-partial first gene are computed directly
on the submitted sequence, with no post-hoc coordinate shifting.

Outputs are the frame-restored, terminal-N-trimmed FASTA and a per-edit TSV.

Usage:
    restore_cds_frames.py [options] --reference-genome PATH --reference-gff PATH <consensus_fasta>

Options:
    --reference-genome PATH     Reference genome FASTA (source of reference CDS).
    --reference-gff PATH        Reference GFF3 with CDS features (gene IDs in `gene=`).
    --protected-genes LIST      Comma-separated reference gene IDs to keep in frame.
                                Defaults to the canonical, non-overlapping HEV
                                genes (ORF1/ORF2/ORF3)
                                [default: D1R26_gp1,D1R26_gp4,D1R26_gp5].
    --output-fasta PATH         Write the frame-restored consensus here (required).
    --changes-tsv PATH          Write the per-gene edit provenance table here (required).
    --miniprot-bin PATH         miniprot executable [default: miniprot].
    --macse-bin PATH            MACSE executable [default: macse].
    -v --verbose                Enable verbose logging.
    -q --quiet                  Suppress log output.
    -V --version                Show the script version and exit.
    -h --help                   Show this help message and exit.
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.3.0"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if not quiet:
        logger.add(sys.stderr, level="DEBUG" if verbose else "INFO")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header, seq = None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq)))
            header, seq = line[1:].rstrip(), []
        else:
            seq.append(line.strip())
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def parse_gff_attrs(field: str) -> dict[str, str]:
    out = {}
    for item in field.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def reference_cds(genome: str, gff_path: Path) -> dict[str, str]:
    """Extract each CDS nucleotide sequence keyed by gene id from a reference GFF."""
    cds: dict[str, str] = {}
    for line in gff_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or "\tCDS\t" not in line:
            continue
        f = line.split("\t")
        start, end, strand = int(f[3]), int(f[4]), f[6]
        gene = parse_gff_attrs(f[8]).get("gene")
        if not gene:
            continue
        sub = genome[start - 1:end]
        cds[gene] = sub if strand == "+" else sub.translate(COMP)[::-1]
    return cds


def locate_genes(miniprot_bin: str, seq: str, reference_proteins: Path) -> dict[str, dict]:
    """Best miniprot hit per reference gene; returns 0-based genome span + strand."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as h:
        h.write(f">query\n{seq}\n")
        tmp = h.name
    try:
        proc = subprocess.run([miniprot_bin, tmp, str(reference_proteins)],
                              capture_output=True, text=True, check=True)
    finally:
        Path(tmp).unlink(missing_ok=True)
    best: dict[str, dict] = {}
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 12 or f[0] in best:
            continue
        best[f[0]] = {"tstart": int(f[7]), "tend": int(f[8]), "strand": f[4]}
    return best


def macse_correct(macse_bin: str, ref_cds: str, cons_cds: str) -> tuple[str, int]:
    """Codon-aware align cons CDS to ref CDS; return frame-restored CDS and frameshift count."""
    with tempfile.TemporaryDirectory() as d:
        ref_fa = Path(d) / "ref.fa"
        lr_fa = Path(d) / "lr.fa"
        out_nt = Path(d) / "nt.fa"
        ref_fa.write_text(f">ref\n{ref_cds}\n")
        lr_fa.write_text(f">cons\n{cons_cds}\n")
        subprocess.run([macse_bin, "-prog", "alignSequences",
                        "-seq", str(ref_fa), "-seq_lr", str(lr_fa),
                        "-out_NT", str(out_nt), "-out_AA", str(Path(d) / "aa.fa")],
                       capture_output=True, text=True, check=True)
        rows = read_fasta(out_nt)
        cons_row = next(s for hdr, s in rows if "cons" in hdr)
    n_fs = cons_row.count("!")
    corrected = cons_row.replace("-", "").replace("!", "N")
    return corrected, n_fs


def restore_record(seq: str, ref_cds: dict[str, str], reference_proteins: Path,
                   protected: list[str], miniprot_bin: str, macse_bin: str,
                   sample: str, changes: list[dict]) -> str:
    spans = locate_genes(miniprot_bin, seq, reference_proteins)
    # Correct 3'-most first so an earlier (5') gene's coordinates stay valid.
    todo = sorted((g for g in protected if g in spans and g in ref_cds),
                  key=lambda g: spans[g]["tstart"], reverse=True)
    for gene in todo:
        sp = spans[gene]
        region = seq[sp["tstart"]:sp["tend"]]
        cons_cds = region if sp["strand"] == "+" else region.translate(COMP)[::-1]
        # Skip the (slow) codon-aware alignment when the gene already translates
        # cleanly in some frame -- only genuinely frameshifted CDS need MACSE.
        if _min_internal_stops(cons_cds) == 0:
            continue
        corrected, n_fs = macse_correct(macse_bin, ref_cds[gene], cons_cds)
        if n_fs == 0:
            continue
        n_added = corrected.count("N") - cons_cds.count("N")
        new_region = corrected if sp["strand"] == "+" else corrected.translate(COMP)[::-1]
        seq = seq[:sp["tstart"]] + new_region + seq[sp["tend"]:]
        logger.info(f"{sample} {gene}: corrected {n_fs} frameshift(s), inserted "
                    f"{n_added} N (region {sp['tstart'] + 1}-{sp['tend']})")
        changes.append({"sequence": sample, "gene": gene, "frameshifts": n_fs,
                        "n_inserted": n_added,
                        "region": f"{sp['tstart'] + 1}-{sp['tend']}"})
    return seq


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    genome = "".join(s for _, s in read_fasta(Path(args["--reference-genome"]))).upper()
    ref_cds = reference_cds(genome, Path(args["--reference-gff"]))
    protected = [g.strip() for g in args["--protected-genes"].split(",") if g.strip()]
    miniprot_bin, macse_bin = args["--miniprot-bin"], args["--macse-bin"]

    # miniprot needs reference proteins to locate genes; translate the ref CDS.
    with tempfile.NamedTemporaryFile("w", suffix=".faa", delete=False) as h:
        for gene, cds in ref_cds.items():
            prot = _translate(cds)
            h.write(f">{gene}\n{prot}\n")
        reference_proteins = Path(h.name)

    changes: list[dict] = []
    out_records = []
    try:
        for header, seq in read_fasta(Path(args["<consensus_fasta>"])):
            sample = header.split()[0]
            corrected = restore_record(seq.upper(), ref_cds, reference_proteins,
                                       protected, miniprot_bin, macse_bin, sample, changes)
            # NCBI does not allow terminal Ns. Trim leading/trailing N runs before
            # annotation so feature coordinates and codon_start are computed on the
            # final sequence (no post-hoc coordinate shifting needed).
            trimmed = corrected.strip("Nn")
            n5 = len(corrected) - len(corrected.lstrip("Nn"))
            n3 = len(corrected) - len(corrected.rstrip("Nn"))
            if n5 or n3:
                logger.info(f"{sample}: trimmed {n5} 5' and {n3} 3' terminal N(s).")
                changes.append({"sequence": sample, "gene": "-", "frameshifts": 0,
                                "n_inserted": -(n5 + n3),
                                "region": f"trimmed 5':{n5} 3':{n3}"})
            out_records.append((header, trimmed))
    finally:
        reference_proteins.unlink(missing_ok=True)

    out_fasta = Path(args["--output-fasta"])
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with out_fasta.open("w", encoding="utf-8", newline="\n") as out:
        for header, seq in out_records:
            out.write(f">{header}\n")
            for i in range(0, len(seq), 70):
                out.write(seq[i:i + 70] + "\n")

    cols = ["sequence", "gene", "frameshifts", "n_inserted", "region"]
    Path(args["--changes-tsv"]).parent.mkdir(parents=True, exist_ok=True)
    with Path(args["--changes-tsv"]).open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(cols) + "\n")
        for c in changes:
            out.write("\t".join(str(c[k]) for k in cols) + "\n")

    logger.info(f"{len(changes)} gene(s) frame-restored across {len(out_records)} sequence(s).")
    return 0


_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON = {a + b + c: _AAS[i]
          for i, (a, b, c) in enumerate((a, b, c) for a in _BASES for b in _BASES for c in _BASES)}


def _translate(seq: str) -> str:
    return "".join(_CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3)).rstrip("*")


def _min_internal_stops(seq: str) -> int:
    """Fewest internal stop codons over the three forward frames."""
    best = None
    for f in range(3):
        prot = "".join(_CODON.get(seq[i:i + 3], "X") for i in range(f, len(seq) - 2, 3))
        n = prot[:-1].count("*")
        best = n if best is None else min(best, n)
    return best


if __name__ == "__main__":
    raise SystemExit(main())
