#!/usr/bin/env python3
"""
Repoint a selected-candidates table at the frame-restored consensus sequences.

Downstream analyses (phylogenetics) consume the assembly step's
`selected_candidates.tsv`, whose `Consensus FASTA` column points at the raw
consensus. After frame restoration the corrected sequences are the ones that
should be carried forward, so this script rewrites that column to the per-sample
corrected FASTA (keeping every quality metric column unchanged). Rows whose
status is not `ok` are passed through untouched.

Usage:
    build_corrected_candidates.py [options] <selected_candidates_tsv>

Options:
    --consensus-dir DIR     Run-relative directory holding the corrected FASTAs
                            named `<Sample>.<assembler>.corrected.fasta` (required).
    --output PATH           Write the repointed candidates TSV here (required).
    -v --verbose            Enable verbose logging.
    -q --quiet              Suppress log output.
    -V --version            Show the script version and exit.
    -h --help               Show this help message and exit.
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

    consensus_dir = args["--consensus-dir"].rstrip("/")
    src = Path(args["<selected_candidates_tsv>"])
    rows = list(csv.DictReader(src.open(encoding="utf-8"), delimiter="\t"))
    if not rows:
        logger.warning(f"`{src}` has no data rows.")
    fields = rows[0].keys() if rows else []
    for col in ("Sample", "Selected assembler", "Status", "Consensus FASTA"):
        if rows and col not in fields:
            raise SystemExit(f"`{src}` is missing required column `{col}`.")

    repointed = 0
    for row in rows:
        if row.get("Status", "").strip() != "ok":
            continue
        sample = row["Sample"].strip()
        assembler = row["Selected assembler"].strip()
        row["Consensus FASTA"] = f"{consensus_dir}/{sample}.{assembler}.corrected.fasta"
        repointed += 1

    out = Path(args["--output"])
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fields), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    logger.info(f"Repointed {repointed} candidate(s) to corrected consensus under `{consensus_dir}`.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
