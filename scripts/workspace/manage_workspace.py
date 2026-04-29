#!/usr/bin/env python3
"""
Manage the external workspace layout used by the HEV-C1 pipeline.

Usage:
    manage_workspace.py init-workspace <workspace_dir>
    manage_workspace.py init-input-set <workspace_dir> <input_set_id>
    manage_workspace.py init-refdata-set <workspace_dir> <refdata_set_id>
    manage_workspace.py init-run <workspace_dir> <run_id> <input_set_id>
        <refdata_set_id> [<derived_set_id>]
    manage_workspace.py check-workspace <workspace_dir> <run_id>

The script creates and validates the workspace tree, shared datasets, and
run-local configuration expected by the wrappers in `code/bin/`.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from string import Template


RUN_SUBDIRS = [
    "config",
    "logs",
    "nxf_home",
    "work",
    "outs",
    "results",
    "reports",
]

REQUIRED_WORKSPACE_DIRS = [
    "shared/conda/envs",
    "shared/conda/pkgs",
    "shared/input_sets",
    "shared/refdata_sets",
    "shared/derived_sets",
    "runs",
]

ALLOWED_USER_PARAMS = {
    "threads",
    "auto_prepare_refdata",
    "force_refdata_download",
    "input_qc_quality_cutoff",
    "input_qc_min_length",
    "input_qc_detect_adapter_for_pe",
    "input_qc_trim_poly_g",
    "host_depletion_rat_reference_id",
    "host_depletion_human_reference_id",
    "taxonomy_assembly_classifier",
    "taxonomy_assembly_classification_stage",
    "taxonomy_assembly_kraken_db",
    "taxonomy_assembly_centrifuge_db",
    "taxonomy_assembly_read_selection_taxid",
    "taxonomy_assembly_run_megahit",
    "taxonomy_assembly_run_metaspades",
    "taxonomy_assembly_consensus_min_depth",
}

MANAGED_RUNTIME_PARAMS = {
    "reference_manifest",
    "refdata_dir",
    "input_qc_manifest",
    "host_depletion_manifest",
    "host_depletion_index_dir",
    "taxonomy_assembly_manifest",
    "taxonomy_assembly_hev_reference_panel",
    "taxonomy_assembly_derived_dir",
}


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def template_dir() -> Path:
    return repo_root() / "config" / "templates"


def metadata_template_dir() -> Path:
    return repo_root() / "metadata" / "templates"


def fail(message: str) -> None:
    raise SystemExit(message)


def ensure_workspace_root(workspace_dir: Path) -> None:
    for rel_path in REQUIRED_WORKSPACE_DIRS:
        (workspace_dir / rel_path).mkdir(parents=True, exist_ok=True)


def write_file(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def copy_if_missing(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        shutil.copy2(source, target)


def init_workspace(workspace_dir: Path) -> int:
    ensure_workspace_root(workspace_dir)
    return 0


def init_input_set(workspace_dir: Path, input_set_id: str) -> int:
    ensure_workspace_root(workspace_dir)
    input_set_dir = workspace_dir / "shared" / "input_sets" / input_set_id
    (input_set_dir / "input_data").mkdir(parents=True, exist_ok=True)
    copy_if_missing(
        metadata_template_dir() / "samples.tsv",
        input_set_dir / "metadata" / "samples.tsv",
    )
    return 0


def init_refdata_set(workspace_dir: Path, refdata_set_id: str) -> int:
    ensure_workspace_root(workspace_dir)
    refdata_set_dir = workspace_dir / "shared" / "refdata_sets" / refdata_set_id
    (refdata_set_dir / "refdata").mkdir(parents=True, exist_ok=True)
    copy_if_missing(
        metadata_template_dir() / "reference_accessions.tsv",
        refdata_set_dir / "metadata" / "reference_accessions.tsv",
    )
    return 0


def render_run_config(
    workspace_dir: Path,
    run_dir: Path,
    input_set_id: str,
    refdata_set_id: str,
    derived_set_id: str,
) -> str:
    template_path = template_dir() / "run.nextflow.config.in"
    template = Template(template_path.read_text(encoding="utf-8"))
    code_config_path = os.path.relpath(repo_root() / "nextflow.config", run_dir / "config")
    reference_manifest = (
        "../../shared/refdata_sets/"
        f"{refdata_set_id}/metadata/reference_accessions.tsv"
    )
    samples_manifest = (
        "../../shared/input_sets/"
        f"{input_set_id}/metadata/samples.tsv"
    )
    refdata_dir = (
        "../../shared/refdata_sets/"
        f"{refdata_set_id}/refdata"
    )
    host_depletion_index_dir = (
        "../../shared/derived_sets/"
        f"{derived_set_id}/derived_data/host_depletion/indexes"
    )
    hev_reference_panel = (
        "../../shared/refdata_sets/"
        f"{refdata_set_id}/refdata/hev_c1_reference/NC_038504.1.fasta"
    )
    taxonomy_assembly_derived_dir = (
        "../../shared/derived_sets/"
        f"{derived_set_id}/derived_data/taxonomy_assembly"
    )
    return template.substitute(
        CODE_CONFIG_PATH=code_config_path,
        REFERENCE_MANIFEST=reference_manifest,
        REFDATA_DIR=refdata_dir,
        SAMPLES_MANIFEST=samples_manifest,
        HOST_DEPLETION_INDEX_DIR=host_depletion_index_dir,
        HEV_REFERENCE_PANEL=hev_reference_panel,
        TAXONOMY_ASSEMBLY_DERIVED_DIR=taxonomy_assembly_derived_dir,
    )


def init_run(
    workspace_dir: Path,
    run_id: str,
    input_set_id: str,
    refdata_set_id: str,
    derived_set_id: str | None,
) -> int:
    ensure_workspace_root(workspace_dir)
    init_input_set(workspace_dir, input_set_id)
    init_refdata_set(workspace_dir, refdata_set_id)

    resolved_derived_set_id = derived_set_id or run_id
    derived_set_dir = (
        workspace_dir / "shared" / "derived_sets" / resolved_derived_set_id
    )
    (derived_set_dir / "derived_data").mkdir(parents=True, exist_ok=True)
    (derived_set_dir / "provenance").mkdir(parents=True, exist_ok=True)

    run_dir = workspace_dir / "runs" / run_id
    for subdir in RUN_SUBDIRS:
        (run_dir / subdir).mkdir(parents=True, exist_ok=True)

    user_config_template = template_dir() / "user.config"
    copy_if_missing(user_config_template, run_dir / "config" / "user.config")

    run_config = render_run_config(
        workspace_dir=workspace_dir,
        run_dir=run_dir,
        input_set_id=input_set_id,
        refdata_set_id=refdata_set_id,
        derived_set_id=resolved_derived_set_id,
    )
    write_file(run_dir / "config" / "nextflow.config", run_config)

    manifest = {
        "input_set_id": input_set_id,
        "refdata_set_id": refdata_set_id,
        "derived_set_id": resolved_derived_set_id,
        "analysis": "main_pipeline",
        "entrypoint": "pipelines/main.nf",
        "created_at": datetime.now(timezone.utc).isoformat(),
        "code_repo_relative_path": os.path.relpath(repo_root(), run_dir),
        "notes": "",
        "parameter_profile": None,
    }
    write_file(
        run_dir / "run_manifest.json",
        json.dumps(manifest, indent=2) + "\n",
    )
    return 0


def parse_param_assignments(config_path: Path) -> dict[str, str]:
    assignments: dict[str, str] = {}
    for line in config_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped.startswith("params.") or "=" not in stripped:
            continue
        left, right = stripped.split("=", 1)
        key = left.strip().removeprefix("params.")
        value = right.strip()
        if value.startswith("'") and value.endswith("'"):
            assignments[key] = value[1:-1]
    return assignments


def ensure_readable_tsv(path: Path, required_header: str) -> None:
    if not path.is_file():
        fail(f"Expected file was not found: `{path}`.")
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        fail(f"Expected TSV is empty: `{path}`.")
    if required_header not in lines[0].split("\t"):
        fail(
            f"Expected TSV `{path}` is missing required column "
            f"`{required_header}`."
        )


def resolve_relative(base_dir: Path, relative_path: str) -> Path:
    return (base_dir / relative_path).resolve()


def assert_not_under(path: Path, disallowed_root: Path, label: str) -> None:
    try:
        path.relative_to(disallowed_root)
    except ValueError:
        return
    fail(f"{label} resolves under the code repository: `{path}`.")


def validate_user_config(user_config_path: Path) -> None:
    assignments = parse_param_assignments(user_config_path)
    unexpected = sorted(set(assignments) - ALLOWED_USER_PARAMS)
    if unexpected:
        fail(
            "Run-local user.config contains unsupported or path-like params: "
            + ", ".join(unexpected)
        )


def validate_run_config(
    run_dir: Path,
    run_manifest: dict[str, object],
    config_path: Path,
) -> None:
    assignments = parse_param_assignments(config_path)
    expected = {
        "reference_manifest": (
            "../../shared/refdata_sets/"
            f"{run_manifest['refdata_set_id']}/metadata/reference_accessions.tsv"
        ),
        "refdata_dir": (
            "../../shared/refdata_sets/"
            f"{run_manifest['refdata_set_id']}/refdata"
        ),
        "input_qc_manifest": (
            "../../shared/input_sets/"
            f"{run_manifest['input_set_id']}/metadata/samples.tsv"
        ),
        "host_depletion_manifest": (
            "../../shared/input_sets/"
            f"{run_manifest['input_set_id']}/metadata/samples.tsv"
        ),
        "host_depletion_index_dir": (
            "../../shared/derived_sets/"
            f"{run_manifest['derived_set_id']}/derived_data/host_depletion/indexes"
        ),
        "taxonomy_assembly_manifest": (
            "../../shared/input_sets/"
            f"{run_manifest['input_set_id']}/metadata/samples.tsv"
        ),
        "taxonomy_assembly_hev_reference_panel": (
            "../../shared/refdata_sets/"
            f"{run_manifest['refdata_set_id']}/refdata/hev_c1_reference/NC_038504.1.fasta"
        ),
        "taxonomy_assembly_derived_dir": (
            "../../shared/derived_sets/"
            f"{run_manifest['derived_set_id']}/derived_data/taxonomy_assembly"
        ),
    }

    missing = [key for key in expected if assignments.get(key) != expected[key]]
    if missing:
        fail(
            "Run-local nextflow.config does not match the managed workspace "
            "path contract for: " + ", ".join(sorted(missing))
        )

    code_root = repo_root().resolve()
    for key, value in expected.items():
        assert_not_under(resolve_relative(run_dir, value), code_root, key)


def check_workspace(workspace_dir: Path, run_id: str) -> int:
    ensure_workspace_root(workspace_dir)

    run_dir = workspace_dir / "runs" / run_id
    if not run_dir.is_dir():
        fail(f"Run directory was not found: `{run_dir}`.")

    for subdir in RUN_SUBDIRS:
        target = run_dir / subdir
        if not target.is_dir():
            fail(f"Run subdirectory was not found: `{target}`.")

    run_manifest_path = run_dir / "run_manifest.json"
    if not run_manifest_path.is_file():
        fail(f"Run manifest was not found: `{run_manifest_path}`.")
    run_manifest = json.loads(run_manifest_path.read_text(encoding="utf-8"))
    required_keys = [
        "input_set_id",
        "refdata_set_id",
        "derived_set_id",
        "analysis",
        "entrypoint",
        "created_at",
        "code_repo_relative_path",
        "notes",
    ]
    for key in required_keys:
        if key not in run_manifest:
            fail(f"Run manifest is missing required key `{key}`.")

    input_manifest = (
        workspace_dir
        / "shared"
        / "input_sets"
        / str(run_manifest["input_set_id"])
        / "metadata"
        / "samples.tsv"
    )
    ref_manifest = (
        workspace_dir
        / "shared"
        / "refdata_sets"
        / str(run_manifest["refdata_set_id"])
        / "metadata"
        / "reference_accessions.tsv"
    )
    derived_dir = (
        workspace_dir
        / "shared"
        / "derived_sets"
        / str(run_manifest["derived_set_id"])
        / "derived_data"
    )

    ensure_readable_tsv(input_manifest, "sample_id")
    ensure_readable_tsv(ref_manifest, "reference_id")
    if not derived_dir.is_dir():
        fail(f"Derived-data directory was not found: `{derived_dir}`.")

    user_config_path = run_dir / "config" / "user.config"
    run_config_path = run_dir / "config" / "nextflow.config"
    if not user_config_path.is_file():
        fail(f"Run-local user.config was not found: `{user_config_path}`.")
    if not run_config_path.is_file():
        fail(f"Run-local nextflow.config was not found: `{run_config_path}`.")

    validate_user_config(user_config_path)
    validate_run_config(run_dir, run_manifest, run_config_path)

    code_root = repo_root().resolve()
    for relative_name in ["outs", "results", "work", "logs", "nxf_home"]:
        assert_not_under((run_dir / relative_name).resolve(), code_root, relative_name)

    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    init_workspace_parser = subparsers.add_parser("init-workspace")
    init_workspace_parser.add_argument("workspace_dir")

    init_input_set_parser = subparsers.add_parser("init-input-set")
    init_input_set_parser.add_argument("workspace_dir")
    init_input_set_parser.add_argument("input_set_id")

    init_refdata_set_parser = subparsers.add_parser("init-refdata-set")
    init_refdata_set_parser.add_argument("workspace_dir")
    init_refdata_set_parser.add_argument("refdata_set_id")

    init_run_parser = subparsers.add_parser("init-run")
    init_run_parser.add_argument("workspace_dir")
    init_run_parser.add_argument("run_id")
    init_run_parser.add_argument("input_set_id")
    init_run_parser.add_argument("refdata_set_id")
    init_run_parser.add_argument("derived_set_id", nargs="?")

    check_workspace_parser = subparsers.add_parser("check-workspace")
    check_workspace_parser.add_argument("workspace_dir")
    check_workspace_parser.add_argument("run_id")

    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if args.command == "init-workspace":
        return init_workspace(Path(args.workspace_dir).resolve())
    if args.command == "init-input-set":
        return init_input_set(Path(args.workspace_dir).resolve(), args.input_set_id)
    if args.command == "init-refdata-set":
        return init_refdata_set(Path(args.workspace_dir).resolve(), args.refdata_set_id)
    if args.command == "init-run":
        return init_run(
            workspace_dir=Path(args.workspace_dir).resolve(),
            run_id=args.run_id,
            input_set_id=args.input_set_id,
            refdata_set_id=args.refdata_set_id,
            derived_set_id=args.derived_set_id,
        )
    if args.command == "check-workspace":
        return check_workspace(Path(args.workspace_dir).resolve(), args.run_id)
    parser.error("Unsupported command.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
