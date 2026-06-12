#!/usr/bin/env python3
"""
Bundle the per-sample final sequences and feature tables for NCBI submission.

Concatenates the frame-restored consensus FASTAs into a single multi-FASTA
(`.fsa`) and the per-sample NCBI feature tables into a single `.tbl`, giving both
a clean sequence id (the sample, e.g. `HAR0030`) so they pair correctly in
table2asn and avoid pipe characters in the SeqID.

A consensus is included in the submission only when it meets both prerequisites:
  1. it has a feature table (at least one annotated gene), and
  2. at least `--min-breadth` percent of the genome is covered at >= `--min-depth`
     reads (computed from the per-base depth table).
Short, uninformative or poorly covered fragments are therefore dropped. Pass
--keep-unannotated to include feature-less sequences as sequence-only records;
the coverage gate is applied only when a per-sample depth table is available.

Usage:
    bundle_submission.py [options] --output-fasta PATH --output-tbl PATH

Options:
    --input-dir DIR       Directory holding `<sample>.*.corrected.fasta`,
                          `<sample>.*.tbl` and `<sample>.*.depth.tsv` (Nextflow
                          stages them here) [default: .].
    --fasta-glob PAT      Glob for the corrected consensus FASTAs [default: *.corrected.fasta].
    --tbl-glob PAT        Glob for the per-sample feature tables [default: *.tbl].
    --depth-glob PAT      Glob for the per-base depth tables [default: *.depth.tsv].
    --min-depth INT       Depth required to count a base as covered [default: 10].
    --min-breadth FLOAT   Percent of the genome that must reach --min-depth [default: 80].
    --keep-unannotated    Include consensuses that have no feature table as
                          sequence-only records (default: exclude them).
    --output-fasta PATH   Write the concatenated multi-FASTA (.fsa) here (required).
    --output-tbl PATH     Write the combined feature table here (required).
    --output-src PATH     Also write an NCBI source-modifiers table for the kept
                          sequences (table2asn `-src-file`), built from the
                          metadata columns below.
    --metadata PATH       Sample metadata TSV (samples.tsv) with the source fields.
    --sample-col NAME     Sample-id column [default: sample_id].
    --organism-col NAME   organism column [default: organism].
    --date-col NAME       collection_date column [default: collection_date].
    --country-col NAME    country column [default: country].
    --latlon-col NAME     lat_lon column [default: lat_lon].
    --host-col NAME       host column [default: host_species].
    --source-col NAME     isolation_source column [default: sample_type].
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import sys
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"


def sample_id(path: Path) -> str:
    """Clean submission id = filename up to the first dot (e.g. HAR0030)."""
    return path.name.split(".")[0]


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    logger.remove()
    if not args["--quiet"]:
        logger.add(sys.stderr, level="DEBUG" if args["--verbose"] else "INFO")

    input_dir = Path(args["--input-dir"])
    consensus = sorted(input_dir.glob(args["--fasta-glob"]))
    tbls = sorted(input_dir.glob(args["--tbl-glob"]))
    depths = {sample_id(d): d for d in input_dir.glob(args["--depth-glob"])}
    keep_unannotated = bool(args["--keep-unannotated"])
    min_depth = int(args["--min-depth"])
    min_breadth = float(args["--min-breadth"])
    if not consensus:
        raise SystemExit(f"No consensus FASTAs matching `{args['--fasta-glob']}` in {input_dir}.")

    annotated = {sample_id(t) for t in tbls if t.read_text(encoding="utf-8").strip()}

    def breadth_at_depth(depth_tsv: Path) -> float:
        total = covered = 0
        for line in depth_tsv.read_text(encoding="utf-8").splitlines():
            cols = line.split("\t")
            if len(cols) >= 3:
                total += 1
                if int(cols[3 - 1]) >= min_depth:
                    covered += 1
        return 100.0 * covered / total if total else 0.0

    def included(sid: str) -> bool:
        if sid not in annotated and not keep_unannotated:
            logger.info(f"{sid}: no annotations -- excluded from submission.")
            return False
        if depths:  # apply the coverage gate only when depth tables are available
            depth_tsv = depths.get(sid)
            if depth_tsv is None:
                logger.warning(f"{sid}: no depth table -- excluded (coverage unverifiable).")
                return False
            breadth = breadth_at_depth(depth_tsv)
            if breadth < min_breadth:
                logger.info(f"{sid}: {breadth:.1f}% covered at >={min_depth}X "
                            f"< {min_breadth}% -- excluded (low coverage).")
                return False
        return True

    keep = {sample_id(f) for f in consensus if included(sample_id(f))}

    out_fasta = Path(args["--output-fasta"])
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    n_seq = 0
    with out_fasta.open("w", encoding="utf-8", newline="\n") as out:
        for fasta in consensus:
            sid = sample_id(fasta)
            if sid not in keep:
                continue
            for line in fasta.read_text(encoding="utf-8").splitlines():
                out.write((f">{sid}\n") if line.startswith(">") else (line + "\n"))
            n_seq += 1

    out_tbl = Path(args["--output-tbl"])
    out_tbl.parent.mkdir(parents=True, exist_ok=True)
    n_feat = 0
    with out_tbl.open("w", encoding="utf-8", newline="\n") as out:
        for tbl in tbls:
            sid = sample_id(tbl)
            text = tbl.read_text(encoding="utf-8")
            if sid not in keep or not text.strip():
                continue
            for line in text.splitlines():
                if line.startswith(">Feature"):
                    out.write(f">Feature {sid}\n")
                    n_feat += 1
                else:
                    out.write(line + "\n")

    if args["--output-src"]:
        import csv
        meta = {}
        if args["--metadata"]:
            with open(args["--metadata"], encoding="utf-8") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    meta[row.get(args["--sample-col"], "").strip()] = row
        cols = ["Sequence_ID", "organism", "isolate", "collection_date",
                "country", "lat_lon", "host", "isolation_source"]
        src_cols = [args["--organism-col"], args["--date-col"], args["--country-col"],
                    args["--latlon-col"], args["--host-col"], args["--source-col"]]
        out_src = Path(args["--output-src"])
        out_src.parent.mkdir(parents=True, exist_ok=True)
        with out_src.open("w", encoding="utf-8", newline="\n") as out:
            out.write("\t".join(cols) + "\n")
            for sid in sorted(keep):
                row = meta.get(sid, {})
                organism, cdate, country, latlon, host, source = (
                    row.get(c, "").strip() for c in src_cols)
                if not cdate:
                    logger.warning(f"{sid}: no collection_date in metadata.")
                out.write("\t".join([sid, organism, sid, cdate,
                                     country, latlon, host, source]) + "\n")
        logger.info(f"Wrote source modifiers for {len(keep)} sequence(s).")

    logger.info(f"Bundled {n_seq} sequence(s) and {n_feat} feature block(s) for submission.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
