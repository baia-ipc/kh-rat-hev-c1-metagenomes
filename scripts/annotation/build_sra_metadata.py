#!/usr/bin/env python3
"""
Build the BioSample and SRA metadata tables for an SRA submission of the reads.

From the sample metadata table (samples.tsv) this writes two tab-delimited files:

  * a BioSample attributes table (one row per sample: organism, isolate, tissue,
    geo_loc_name, collection_date), and
  * an SRA library/run table (one row per sample: library_ID, title, library_*
    descriptors, platform/instrument, and the paired FASTQ filenames).

Constant library descriptors (strategy/source/selection/layout, instrument) are
options with sensible defaults; per-sample values are read from the metadata
columns. All input samples are included (SRA archives the raw reads regardless
of downstream assembly quality).

Usage:
    build_sra_metadata.py [options] --metadata PATH --output-biosample PATH --output-sra PATH

Options:
    --metadata PATH        Sample metadata TSV (samples.tsv).
    --sample-col NAME      Sample-id column [default: sample_id].
    --organism-col NAME    BioSample organism column [default: host_species].
    --tissue-col NAME      Tissue / isolation_source column [default: sample_type].
    --age-col NAME         age column [default: age].
    --devstage-col NAME    dev_stage column [default: dev_stage].
    --sex-col NAME         sex column [default: sex].
    --null-value S         Value for empty required attributes [default: not collected].
    --country-col NAME     geo_loc_name column [default: country].
    --latlon-col NAME      lat_lon column [default: lat_lon].
    --date-col NAME        collection_date column [default: collection_date].
    --read1-col NAME       Forward-read path column [default: input_read1].
    --read2-col NAME       Reverse-read path column [default: input_read2].
    --library-strategy S   [default: RNA-Seq].
    --library-source S     [default: METATRANSCRIPTOMIC].
    --library-selection S  [default: RANDOM].
    --library-layout S     [default: paired].
    --platform S           [default: ILLUMINA].
    --instrument-model S   [default: Illumina NovaSeq 6000].
    --title-template S     Python format string for the run title
                           [default: Metatranscriptomic sequencing of {organism} {tissue} ({sample})].
    --design-description S  [default: Total RNA metatranscriptomic sequencing of rat liver].
    --output-biosample PATH  Write the BioSample attributes table here (required).
    --output-sra PATH      Write the SRA library/run table here (required).
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "0.1.0"


def main() -> int:
    args = docopt(__doc__, version=VERSION)
    logger.remove()
    if not args["--quiet"]:
        logger.add(sys.stderr, level="DEBUG" if args["--verbose"] else "INFO")

    with open(args["--metadata"], encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    def col(row, key):
        return row.get(args[key], "").strip()

    biosample_cols = ["sample_name", "organism", "isolate", "isolation_source",
                      "tissue", "age", "dev_stage", "sex",
                      "geo_loc_name", "lat_lon", "collection_date"]
    sra_cols = ["biosample_accession", "sample_name", "library_ID", "title",
                "library_strategy", "library_source", "library_selection",
                "library_layout", "platform", "instrument_model",
                "design_description", "filetype", "filename", "filename2"]

    bio = Path(args["--output-biosample"])
    sra = Path(args["--output-sra"])
    bio.parent.mkdir(parents=True, exist_ok=True)
    sra.parent.mkdir(parents=True, exist_ok=True)

    with bio.open("w", encoding="utf-8", newline="\n") as bo, \
         sra.open("w", encoding="utf-8", newline="\n") as so:
        bw = csv.writer(bo, delimiter="\t")
        sw = csv.writer(so, delimiter="\t")
        bw.writerow(biosample_cols)
        sw.writerow(sra_cols)
        for row in rows:
            sample = col(row, "--sample-col")
            organism = col(row, "--organism-col")
            tissue = col(row, "--tissue-col")
            country = col(row, "--country-col")
            latlon = col(row, "--latlon-col")
            cdate = col(row, "--date-col")
            null = args["--null-value"]
            age = col(row, "--age-col") or null
            dev_stage = col(row, "--devstage-col") or null
            sex = col(row, "--sex-col") or null
            r1 = Path(col(row, "--read1-col")).name
            r2 = Path(col(row, "--read2-col")).name
            if not sample:
                continue
            bw.writerow([sample, organism, sample, tissue, tissue, age, dev_stage, sex,
                         country, latlon, cdate])
            title = args["--title-template"].format(
                organism=organism, tissue=tissue, sample=sample)
            sw.writerow(["", sample, sample, title, args["--library-strategy"],
                         args["--library-source"], args["--library-selection"],
                         args["--library-layout"], args["--platform"],
                         args["--instrument-model"], args["--design-description"],
                         "fastq", r1, r2])

    logger.info(f"Wrote BioSample ({len(rows)} samples) and SRA metadata tables.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
