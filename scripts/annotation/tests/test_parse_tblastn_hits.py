from __future__ import annotations

import csv
import importlib.util
import pathlib
import sys


ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def load_module(name: str, path: pathlib.Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


PARSE = load_module("parse_tblastn_hits", ROOT / "parse_tblastn_hits.py")


REF_HEADER = [
    "feature_id",
    "feature_type",
    "gene_name",
    "orf_label",
    "product",
    "accession",
    "start",
    "end",
    "strand",
    "length_aa",
]


def write_reference(path: pathlib.Path, genes: list[tuple[str, int]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(REF_HEADER)
        for idx, (gene, length) in enumerate(genes):
            writer.writerow(
                [
                    f"feat_{idx + 1}",
                    "CDS",
                    gene,
                    "",
                    f"{gene} product",
                    "NC_TEST.1",
                    str(100 + idx * 200),
                    str(100 + idx * 200 + length * 3),
                    "+",
                    str(length),
                ]
            )


def write_blast(path: pathlib.Path, rows: list[list[str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows(rows)


def read_summary(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_tblastn_full_partial_absent(tmp_path):
    reference = tmp_path / "ref.tsv"
    write_reference(reference, [("ORF1", 100), ("ORF2", 100), ("ORF3", 100)])

    hits = tmp_path / "hits.tsv"
    # ORF1: full hit (95% subject coverage at 88% identity)
    # ORF2: partial hit (40% subject coverage at 60% identity)
    # ORF3: no hits at all
    write_blast(
        hits,
        [
            ["ORF1", "contig_1", "88.00", "95", "5", "0", "1", "95", "1", "285", "1e-50", "200", "100", "8000"],
            ["ORF2", "contig_2", "60.00", "40", "10", "0", "1", "40", "100", "220", "1e-10", "120", "100", "4000"],
        ],
    )

    summary = tmp_path / "summary.tsv"
    PARSE.parse_tblastn(
        sample="sampleA",
        assembler="megahit",
        hits_path=str(hits),
        reference_features=str(reference),
        summary_tsv=str(summary),
        full_subject_cov=0.80,
        full_identity=0.70,
        partial_subject_cov=0.30,
        partial_identity=0.50,
    )
    rows = read_summary(summary)
    assert len(rows) == 3
    by_gene = {row["gene_name"]: row for row in rows}
    assert by_gene["ORF1"]["status"] == "full"
    assert by_gene["ORF1"]["best_contig"] == "contig_1"
    assert by_gene["ORF2"]["status"] == "partial"
    assert by_gene["ORF3"]["status"] == "absent"
    assert by_gene["ORF3"]["best_contig"] == ""


def test_tblastn_merges_overlapping_hsps(tmp_path):
    reference = tmp_path / "ref.tsv"
    write_reference(reference, [("ORF1", 100)])
    hits = tmp_path / "hits.tsv"
    write_blast(
        hits,
        [
            ["ORF1", "contig_1", "85.00", "60", "5", "0", "1", "60", "1", "180", "1e-20", "150", "100", "8000"],
            ["ORF1", "contig_1", "82.00", "60", "5", "0", "41", "100", "300", "480", "1e-20", "150", "100", "8000"],
        ],
    )
    summary = tmp_path / "summary.tsv"
    PARSE.parse_tblastn(
        sample="sampleB",
        assembler="megahit",
        hits_path=str(hits),
        reference_features=str(reference),
        summary_tsv=str(summary),
        full_subject_cov=0.80,
        full_identity=0.70,
        partial_subject_cov=0.30,
        partial_identity=0.50,
    )
    rows = read_summary(summary)
    assert rows[0]["status"] == "full"  # 1-60 + 41-100 merged → 1-100 = 100% coverage
    assert float(rows[0]["subject_cov_fraction"]) == 1.0
