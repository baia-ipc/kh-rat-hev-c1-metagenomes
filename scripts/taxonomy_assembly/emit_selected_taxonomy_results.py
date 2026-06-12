#!/usr/bin/env python3
"""
Copy selected taxonomy-assembly deliverables into the results tree.

Usage:
    emit_selected_taxonomy_results.py [options] <selection_tsv> <runtime_root>
        <results_taxonomy_dir> <results_assembly_dir> <results_consensus_dir>

Arguments:
    <selection_tsv>          Selected-candidate table.
    <runtime_root>           Run root used to resolve published output paths.
    <results_taxonomy_dir>   Run-relative taxonomy results directory.
    <results_assembly_dir>   Run-relative assembly results directory.
    <results_consensus_dir>  Run-relative consensus results directory.

Options:
    -t --summary-tsv PATH  Write a copied-results summary TSV to PATH.
    --no-assembly-copy     Do not copy the draft assembly into results (it is an
                           intermediate, refined downstream); record its source path.
    --no-consensus-copy    Do not copy the draft consensus into results (the
                           frame-restored consensus is the final deliverable);
                           record its source path.
    -v --verbose           Enable verbose logging.
    -q --quiet             Suppress log output.
    -V --version           Show the script version and exit.
    -h --help              Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import shutil
import sys
from collections.abc import Iterable

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def require_option(value: str | None, option_name: str) -> str:
    if value:
        return value
    raise SystemExit(f"Missing required option `{option_name}`.")


def resolve(runtime_root: pathlib.Path, rel_path: str) -> pathlib.Path:
    return (runtime_root / rel_path).resolve()


def resolve_existing(runtime_root: pathlib.Path, rel_path: str) -> pathlib.Path:
    candidate = resolve(runtime_root, rel_path)
    basename = pathlib.Path(rel_path).name
    matches = sorted(
        runtime_root.glob(f"work/**/{basename}"),
        key=lambda path: (path.stat().st_mtime_ns, str(path)),
    )
    nonempty_matches = [
        path
        for path in matches
        if path.is_file() and path.exists() and path.stat().st_size > 0
    ]
    if candidate.is_file() and candidate.stat().st_size > 0 and pathlib.Path(rel_path).parts[:1] != ("results",):
        return candidate
    if nonempty_matches:
        return nonempty_matches[-1].resolve()
    if candidate.exists():
        return candidate
    if not matches:
        raise FileNotFoundError(f"Could not resolve runtime file for {rel_path}")
    if len(matches) > 1:
        logger.warning(
            "Multiple workdir matches found for {} ; using {}", rel_path, matches[-1]
        )
    return matches[-1].resolve()


def copy_selected(path: pathlib.Path, destination_dir: pathlib.Path) -> pathlib.Path:
    destination_dir.mkdir(parents=True, exist_ok=True)
    target = destination_dir / path.name
    if path.resolve() == target.resolve():
        return target
    shutil.copy2(path, target)
    return target


def emit_selected_taxonomy_results(
    selection_tsv: str,
    runtime_root: str,
    results_taxonomy_dir: str,
    results_assembly_dir: str,
    results_consensus_dir: str,
    summary_tsv: str,
    copy_assembly: bool = True,
    copy_consensus: bool = True,
) -> int:
    runtime_root_path = pathlib.Path(runtime_root)
    taxonomy_dir = resolve(runtime_root_path, results_taxonomy_dir)
    assembly_dir = resolve(runtime_root_path, results_assembly_dir)
    consensus_dir = resolve(runtime_root_path, results_consensus_dir)

    summary_rows: list[list[str]] = []
    with pathlib.Path(selection_tsv).open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sample_id = row["Sample"]
            draft_source = resolve_existing(runtime_root_path, row["Draft FASTA"])
            consensus_source = resolve_existing(runtime_root_path, row["Consensus FASTA"])
            coverage_source = resolve_existing(runtime_root_path, row["Coverage TSV"])

            # Drafts are intermediates (refined downstream): keep them in outs/ and
            # only record their source path rather than copying into results/.
            if copy_assembly:
                assembly_path = str(copy_selected(draft_source, assembly_dir).relative_to(runtime_root_path))
            else:
                assembly_path = row["Draft FASTA"]
            if copy_consensus:
                consensus_path = str(copy_selected(consensus_source, consensus_dir).relative_to(runtime_root_path))
            else:
                consensus_path = row["Consensus FASTA"]
            copied_coverage = copy_selected(coverage_source, taxonomy_dir)
            summary_rows.append(
                [
                    sample_id,
                    row["Selected assembler"],
                    row["Status"],
                    assembly_path,
                    consensus_path,
                    str(copied_coverage.relative_to(runtime_root_path)),
                ]
            )

    with pathlib.Path(summary_tsv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Selected assembler",
                "Status",
                "Assembly FASTA",
                "Consensus FASTA",
                "Coverage TSV",
            ]
        )
        writer.writerows(summary_rows)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    selection_tsv = str(arguments["<selection_tsv>"])
    runtime_root = str(arguments["<runtime_root>"])
    results_taxonomy_dir = str(arguments["<results_taxonomy_dir>"])
    results_assembly_dir = str(arguments["<results_assembly_dir>"])
    results_consensus_dir = str(arguments["<results_consensus_dir>"])
    summary_tsv = require_option(arguments["--summary-tsv"], "--summary-tsv")

    sys.exit(
        emit_selected_taxonomy_results(
            selection_tsv=selection_tsv,
            runtime_root=runtime_root,
            results_taxonomy_dir=results_taxonomy_dir,
            results_assembly_dir=results_assembly_dir,
            results_consensus_dir=results_consensus_dir,
            summary_tsv=summary_tsv,
            copy_assembly=not bool(arguments["--no-assembly-copy"]),
            copy_consensus=not bool(arguments["--no-consensus-copy"]),
        )
    )
