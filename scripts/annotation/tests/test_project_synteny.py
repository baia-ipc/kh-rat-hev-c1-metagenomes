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


PROJ = load_module("project_synteny", ROOT / "project_synteny.py")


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


def write_reference(path: pathlib.Path, features: list[tuple[str, int, int, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(REF_HEADER)
        for idx, (gene, start, end, strand) in enumerate(features):
            writer.writerow(
                [
                    f"feat_{idx + 1}",
                    "CDS",
                    gene,
                    "",
                    f"{gene} product",
                    "NC_TEST.1",
                    str(start),
                    str(end),
                    strand,
                    str((end - start + 1) // 3),
                ]
            )


def write_paf(path: pathlib.Path, blocks: list[list[str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        for block in blocks:
            handle.write("\t".join(block) + "\n")


def read_tsv(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_collinear_sample(tmp_path):
    reference = tmp_path / "ref.tsv"
    write_reference(
        reference,
        [
            ("ORF1", 1, 600, "+"),
            ("ORF2", 601, 1200, "+"),
        ],
    )
    paf = tmp_path / "synteny.paf"
    # Reference NC_TEST.1 maps fully (0-1200) onto consensus contig_1 in the forward direction.
    write_paf(
        paf,
        [
            [
                "NC_TEST.1", "1200", "0", "1200", "+",
                "contig_1", "1200", "0", "1200", "1180", "1200", "60",
                "NM:i:20", "tp:A:P",
            ]
        ],
    )
    feature_summary = tmp_path / "features.tsv"
    sample_summary = tmp_path / "sample.tsv"
    PROJ.project_synteny(
        sample="sampleA",
        assembler="megahit",
        paf_path=str(paf),
        reference_features=str(reference),
        consensus_fasta=None,
        feature_summary_tsv=str(feature_summary),
        sample_summary_tsv=str(sample_summary),
        min_block_identity=0.50,
        min_feature_cov=0.50,
    )
    rows = read_tsv(feature_summary)
    assert {row["gene_name"] for row in rows} == {"ORF1", "ORF2"}
    for row in rows:
        assert row["call"] == "full"
        assert row["primary_contig"] == "contig_1"
        assert row["strand_vs_reference"] == "+"
    sample_rows = read_tsv(sample_summary)
    assert sample_rows[0]["Structural status"] == "collinear"
    assert sample_rows[0]["Match reference order?"] == "yes"


def test_inversion_detected(tmp_path):
    reference = tmp_path / "ref.tsv"
    write_reference(
        reference,
        [
            ("ORF1", 1, 600, "+"),
            ("ORF2", 601, 1200, "+"),
        ],
    )
    paf = tmp_path / "synteny.paf"
    # ORF2 region maps as inverted (reference coords 600-1200 on negative strand).
    write_paf(
        paf,
        [
            [
                "NC_TEST.1", "1200", "0", "600", "+",
                "contig_1", "1200", "0", "600", "590", "600", "60",
                "NM:i:10", "tp:A:P",
            ],
            [
                "NC_TEST.1", "1200", "600", "1200", "-",
                "contig_1", "1200", "600", "1200", "590", "600", "60",
                "NM:i:10", "tp:A:P",
            ],
        ],
    )
    feature_summary = tmp_path / "features.tsv"
    sample_summary = tmp_path / "sample.tsv"
    PROJ.project_synteny(
        sample="sampleB",
        assembler="megahit",
        paf_path=str(paf),
        reference_features=str(reference),
        consensus_fasta=None,
        feature_summary_tsv=str(feature_summary),
        sample_summary_tsv=str(sample_summary),
        min_block_identity=0.50,
        min_feature_cov=0.50,
    )
    rows = {row["gene_name"]: row for row in read_tsv(feature_summary)}
    assert rows["ORF1"]["strand_vs_reference"] == "+"
    assert rows["ORF2"]["strand_vs_reference"] == "-"
    sample_rows = read_tsv(sample_summary)
    assert sample_rows[0]["Structural status"] in {"inversion", "rearranged"}
    assert "ORF2" in sample_rows[0]["Inversions"]


def test_incomplete_when_feature_absent(tmp_path):
    reference = tmp_path / "ref.tsv"
    write_reference(
        reference,
        [
            ("ORF1", 1, 600, "+"),
            ("ORF2", 601, 1200, "+"),
        ],
    )
    paf = tmp_path / "synteny.paf"
    # Only ORF1 region aligned; ORF2 has no coverage.
    write_paf(
        paf,
        [
            [
                "NC_TEST.1", "1200", "0", "600", "+",
                "contig_1", "1200", "0", "600", "590", "600", "60",
                "NM:i:10", "tp:A:P",
            ]
        ],
    )
    feature_summary = tmp_path / "features.tsv"
    sample_summary = tmp_path / "sample.tsv"
    PROJ.project_synteny(
        sample="sampleC",
        assembler="megahit",
        paf_path=str(paf),
        reference_features=str(reference),
        consensus_fasta=None,
        feature_summary_tsv=str(feature_summary),
        sample_summary_tsv=str(sample_summary),
        min_block_identity=0.50,
        min_feature_cov=0.50,
    )
    rows = {row["gene_name"]: row for row in read_tsv(feature_summary)}
    assert rows["ORF1"]["call"] == "full"
    assert rows["ORF2"]["call"] == "absent"
    sample_rows = read_tsv(sample_summary)
    assert sample_rows[0]["Structural status"] == "incomplete"
