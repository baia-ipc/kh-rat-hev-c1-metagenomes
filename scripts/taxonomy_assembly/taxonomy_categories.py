#!/usr/bin/env python3
"""
Shared taxonomy helpers for pipeline category summaries.
"""

from __future__ import annotations

import pathlib


DEFAULT_HUMAN_TAXID = "9606"
DEFAULT_BACTERIA_TAXID = "2"
DEFAULT_ARCHAEA_TAXID = "2157"
DEFAULT_VIRAL_TAXID = "10239"
DEFAULT_HEV_C1_TAXID = "3079366"

CATEGORY_ORDER = [
    "human",
    "bacteria",
    "archaea",
    "hev_c1_family",
    "other_viruses",
]


def find_nodes_file(db_path: pathlib.Path) -> pathlib.Path | None:
    candidate_dirs = [
        db_path,
        db_path.parent,
        db_path.parent / "taxonomy",
        db_path.parent / "factory",
    ]
    candidates = [directory / "nodes.dmp" for directory in candidate_dirs]
    candidates.extend(sorted(db_path.parent.glob("taxonomy*/nodes.dmp")))
    candidates.extend(sorted((db_path.parent / "factory").glob("taxonomy*/nodes.dmp")))
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def read_taxonomy_parents(nodes_file: pathlib.Path) -> dict[str, str]:
    parents: dict[str, str] = {}
    with nodes_file.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = [field.strip() for field in line.split("|")]
            if len(fields) < 2:
                continue
            parents[fields[0]] = fields[1]
    return parents


def descends_from(
    taxid: str,
    root_taxid: str,
    parents: dict[str, str],
) -> bool:
    current = taxid
    seen: set[str] = set()
    while current and current not in seen:
        if current == root_taxid:
            return True
        seen.add(current)
        parent = parents.get(current)
        if not parent or parent == current:
            break
        current = parent
    return False


def classify_taxid(
    taxid: str,
    parents: dict[str, str],
    hev_c1_taxid: str = DEFAULT_HEV_C1_TAXID,
) -> str | None:
    if not taxid or taxid == "0":
        return None
    if descends_from(taxid, DEFAULT_HUMAN_TAXID, parents):
        return "human"
    if descends_from(taxid, DEFAULT_BACTERIA_TAXID, parents):
        return "bacteria"
    if descends_from(taxid, DEFAULT_ARCHAEA_TAXID, parents):
        return "archaea"
    if descends_from(taxid, hev_c1_taxid, parents):
        return "hev_c1_family"
    if descends_from(taxid, DEFAULT_VIRAL_TAXID, parents):
        return "other_viruses"
    return None
