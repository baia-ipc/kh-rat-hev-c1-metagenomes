#!/usr/bin/env python3
"""
Subset the phylogeny alignment to the samples and the references of chosen genotypes.

The genome tree is built from an alignment that also carries the outgroup
genotypes (C2/C3/C4). Pairwise identity is reported within HEV-C1 only, so this
keeps every sample plus the references whose `genotype` in the tree reference
metadata is listed, and drops the alignment columns that are gaps in every kept
sequence (they belonged to the removed outgroups and carry no comparison).

A sequence is a reference when its accession (header text before the first `/`)
is in the tree reference metadata; every other sequence is a sample. Samples are
relabelled `<sample>/<country>/<host>/<year>` from the sample metadata, the same
layout the references carry, so the tables read uniformly. A sample without
usable metadata keeps its plain ID.

Usage:
    subset_alignment.py [options] <aligned_fasta> <tree_ref_metadata> <output_fasta>

Arguments:
    <aligned_fasta>      Aligned FASTA the genome tree was built from.
    <tree_ref_metadata>  Tree reference TSV with `accession` and `genotype` columns.
    <output_fasta>       Output aligned FASTA of the kept sequences.

Options:
    -g --genotypes LIST        Comma-separated reference genotypes to keep [default: hev-c1].
    -m --sample-metadata PATH  Sample TSV (`sample_id`, `country`, `host_species`,
                               `collection_date`) used to label the samples.
    -v --verbose               Enable verbose logging.
    -q --quiet                 Suppress log output.
    -V --version               Show the script version and exit.
    -h --help                  Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import re
import sys

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"

UNCOLLECTED = {"", "na", "n/a", "not collected", "not applicable", "missing", "unknown"}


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
            seqs[name] += line
    return seqs


def read_tsv(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def abbreviate_host(host: str) -> str:
    # Same rule the tree reference labels use: Rattus norvegicus -> R.norvegicus
    parts = host.split()
    return f"{parts[0][0].upper()}.{parts[1]}" if len(parts) >= 2 else host


def sample_label(row: dict[str, str]) -> str | None:
    country = row.get("country", "").split(":")[0].replace(" ", "")
    host = row.get("host_species", "").strip()
    year = re.search(r"\d{4}", row.get("collection_date", ""))
    if country.lower() in UNCOLLECTED or host.lower() in UNCOLLECTED or not year:
        return None
    return f"{row['sample_id']}/{country}/{abbreviate_host(host)}/{year.group()}"


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])

    genotypes = {g.strip().lower() for g in args["--genotypes"].split(",") if g.strip()}
    seqs = read_fasta(pathlib.Path(args["<aligned_fasta>"]))
    reference_genotype = {row["accession"]: row["genotype"].strip().lower()
                          for row in read_tsv(pathlib.Path(args["<tree_ref_metadata>"]))}

    labels = {}
    if args["--sample-metadata"]:
        labels = {row["sample_id"]: sample_label(row)
                  for row in read_tsv(pathlib.Path(args["--sample-metadata"]))}
    else:
        logger.info("No sample metadata given; samples keep their plain IDs.")

    kept: dict[str, str] = {}
    dropped = []
    for name, seq in seqs.items():
        accession = name.split("/")[0]
        if accession in reference_genotype:
            if reference_genotype[accession] in genotypes:
                kept[name] = seq
            else:
                dropped.append(name)
            continue
        label = labels.get(accession)
        if args["--sample-metadata"] and label is None:
            logger.warning(f"{accession}: no usable country/host/year in the sample metadata; keeping the plain ID.")
        kept[label or name] = seq

    n_samples = sum(1 for name in kept if name.split("/")[0] not in reference_genotype)
    logger.info(f"Kept {len(kept)} of {len(seqs)} sequences ({n_samples} samples, "
                f"{len(kept) - n_samples} references of {','.join(sorted(genotypes))}); "
                f"dropped {len(dropped)}.")
    for name in dropped:
        logger.debug(f"  dropped {name}")

    length = len(next(iter(kept.values())))
    columns = [i for i in range(length) if any(seq[i] != "-" for seq in kept.values())]
    logger.info(f"Removed {length - len(columns)} all-gap columns; {len(columns)} columns remain.")

    output = pathlib.Path(args["<output_fasta>"])
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for name, seq in kept.items():
            handle.write(f">{name}\n{''.join(seq[i] for i in columns)}\n")
    logger.info(f"Wrote {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
