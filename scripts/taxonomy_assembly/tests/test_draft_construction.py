from __future__ import annotations

import csv
import importlib.util
import json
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


IDENTIFY = load_module("identify_hev_contigs", ROOT / "identify_hev_contigs.py")
BUILD = load_module(
    "build_sample_specific_reference", ROOT / "build_sample_specific_reference.py"
)


CONTIG_HIT_HEADER = [
    "Sample",
    "Assembler",
    "Contig",
    "Best reference",
    "Best identity (%)",
    "Best hit length",
    "Contig length",
    "Query start",
    "Query end",
    "Subject start",
    "Subject end",
    "Orientation",
    "Best bitscore",
    "Reference ambiguity ratio",
    "Qualifying references",
    "Draft eligible",
    "HEV supported",
]


def write_text(path: pathlib.Path, text: str) -> pathlib.Path:
    path.write_text(text, encoding="utf-8")
    return path


def write_contig_hits(path: pathlib.Path, rows: list[list[object]]) -> pathlib.Path:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(CONTIG_HIT_HEADER)
        writer.writerows(rows)
    return path


def read_single_tsv_row(path: pathlib.Path) -> dict[str, str]:
    with path.open("r", encoding="utf-8") as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


def read_fasta_sequence(path: pathlib.Path) -> str:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines()]
    return "".join(line for line in lines if line and not line.startswith(">"))


def run_builder(
    tmp_path: pathlib.Path,
    assembly_fasta_text: str,
    contig_rows: list[list[object]],
    *,
    gap_size: int = 25,
    ambiguity_bitscore_fraction: float = 0.95,
    overlap_min_bp: int = 50,
    overlap_min_identity: float = 98.0,
):
    assembly_fasta = write_text(tmp_path / "assembly.fa", assembly_fasta_text)
    contig_hits = write_contig_hits(tmp_path / "contig_hits.tsv", contig_rows)
    draft_fasta = tmp_path / "draft.fa"
    summary_json = tmp_path / "summary.json"
    summary_tsv = tmp_path / "summary.tsv"
    rc = BUILD.build_sample_specific_reference(
        sample_id="S1",
        assembler="megahit",
        assembly_fasta=str(assembly_fasta),
        contig_hits_tsv=str(contig_hits),
        gap_size=gap_size,
        published_relative_path="outs/draft.fa",
        ambiguity_bitscore_fraction=ambiguity_bitscore_fraction,
        overlap_min_bp=overlap_min_bp,
        overlap_min_identity=overlap_min_identity,
        draft_fasta=str(draft_fasta),
        summary_json=str(summary_json),
        summary_tsv=str(summary_tsv),
    )
    assert rc == 0
    return draft_fasta, summary_json, summary_tsv


def test_identify_hev_contigs_marks_competing_reference_as_ambiguous(tmp_path):
    blast_tsv = write_text(
        tmp_path / "hits.tsv",
        "\n".join(
            [
                "contig1\trefA\t99.0\t120\t200\t7200\t10\t129\t100\t219\t1e-20\t100",
                "contig1\trefB\t98.5\t118\t200\t7200\t12\t129\t500\t617\t1e-19\t96",
            ]
        )
        + "\n",
    )
    summary_json = tmp_path / "summary.json"
    summary_tsv = tmp_path / "summary.tsv"
    output_tsv = tmp_path / "contigs.tsv"

    rc = IDENTIFY.identify_hev_contigs(
        sample_id="S1",
        assembler="megahit",
        blast_tsv=str(blast_tsv),
        min_hit_length=100,
        min_identity=95.0,
        ambiguity_bitscore_fraction=0.95,
        summary_json=str(summary_json),
        summary_tsv=str(summary_tsv),
        output_tsv=str(output_tsv),
    )

    assert rc == 0
    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    row = read_single_tsv_row(output_tsv)
    assert summary["status"] == "ambiguous_hev_contigs"
    assert summary["draft_eligible_contig_count"] == 0
    assert row["Draft eligible"] == "no"
    assert row["HEV supported"] == "yes"
    assert float(row["Reference ambiguity ratio"]) == 0.96


def test_builder_trims_to_aligned_interval_and_keeps_forward_sequence(tmp_path):
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        ">contig1\nAAAACCCCGGGGTTTT\n",
        [
            [
                "S1",
                "megahit",
                "contig1",
                "refA",
                "99.0",
                "8",
                "16",
                "5",
                "12",
                "100",
                "107",
                "forward",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ]
        ],
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert read_fasta_sequence(draft_fasta) == "CCCCGGGG"
    assert summary["trimmed_contig_bp_used"] == 8
    assert summary["draft_length_bp"] == 8


def test_builder_reverse_complements_reverse_oriented_hits(tmp_path):
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        ">contig1\nAAGTCC\n",
        [
            [
                "S1",
                "megahit",
                "contig1",
                "refA",
                "99.0",
                "6",
                "6",
                "1",
                "6",
                "20",
                "15",
                "reverse",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ]
        ],
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert read_fasta_sequence(draft_fasta) == "GGACTT"


def test_builder_joins_non_overlapping_segments_with_capped_gap(tmp_path):
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        ">contig1\nAAAAAAAAAAAAAAAAAAAA\n>contig2\nCCCCCCCCCCCCCCCCCCCC\n",
        [
            [
                "S1",
                "megahit",
                "contig1",
                "refA",
                "99.0",
                "20",
                "20",
                "1",
                "20",
                "1",
                "20",
                "forward",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ],
            [
                "S1",
                "megahit",
                "contig2",
                "refA",
                "99.0",
                "20",
                "20",
                "1",
                "20",
                "31",
                "50",
                "forward",
                "90.0",
                "0.0000",
                "refA:90.00",
                "yes",
                "yes",
            ],
        ],
        gap_size=5,
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert read_fasta_sequence(draft_fasta) == ("A" * 20) + ("N" * 5) + ("C" * 20)
    assert summary["maximum_reference_gap_bp"] == 10


def test_builder_keeps_stronger_nested_segment(tmp_path):
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        ">outer\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>inner\nCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC\n",
        [
            [
                "S1",
                "megahit",
                "outer",
                "refA",
                "99.0",
                "100",
                "100",
                "1",
                "100",
                "100",
                "199",
                "forward",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ],
            [
                "S1",
                "megahit",
                "inner",
                "refA",
                "99.0",
                "60",
                "60",
                "1",
                "60",
                "120",
                "179",
                "forward",
                "120.0",
                "0.0000",
                "refA:120.00",
                "yes",
                "yes",
            ],
        ],
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert summary["placed_contig_count"] == 1
    assert summary["used_contigs"] == ["inner"]
    assert read_fasta_sequence(draft_fasta) == "C" * 60


def test_builder_merges_consistent_overlapping_segments(tmp_path):
    seq1 = ("A" * 10) + ("C" * 50)
    seq2 = ("C" * 50) + ("G" * 10)
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        f">contig1\n{seq1}\n>contig2\n{seq2}\n",
        [
            [
                "S1",
                "megahit",
                "contig1",
                "refA",
                "99.0",
                "60",
                "60",
                "1",
                "60",
                "1",
                "60",
                "forward",
                "110.0",
                "0.0000",
                "refA:110.00",
                "yes",
                "yes",
            ],
            [
                "S1",
                "megahit",
                "contig2",
                "refA",
                "99.0",
                "60",
                "60",
                "1",
                "60",
                "11",
                "70",
                "forward",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ],
        ],
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert summary["overlap_merge_count"] == 1
    assert summary["placed_contig_count"] == 1
    assert read_fasta_sequence(draft_fasta) == ("A" * 10) + ("C" * 50) + ("G" * 10)


def test_builder_rejects_conflicting_overlapping_segments(tmp_path):
    seq1 = ("A" * 10) + ("C" * 50)
    seq2 = ("T" * 50) + ("G" * 10)
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        f">contig1\n{seq1}\n>contig2\n{seq2}\n",
        [
            [
                "S1",
                "megahit",
                "contig1",
                "refA",
                "99.0",
                "60",
                "60",
                "1",
                "60",
                "1",
                "60",
                "forward",
                "110.0",
                "0.0000",
                "refA:110.00",
                "yes",
                "yes",
            ],
            [
                "S1",
                "megahit",
                "contig2",
                "refA",
                "99.0",
                "60",
                "60",
                "1",
                "60",
                "11",
                "70",
                "forward",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ],
        ],
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "conflicting_hev_layout"
    assert summary["overlap_conflict_count"] == 1
    assert summary["conflict_left_contigs"] == ["contig1"]
    assert summary["conflict_right_contigs"] == ["contig2"]
    assert summary["conflict_left_ref_interval"] == "1-60"
    assert summary["conflict_right_ref_interval"] == "11-70"
    assert summary["conflict_overlap_bp"] == 50
    assert summary["conflict_overlap_identity_pct"] == 0.0
    assert read_fasta_sequence(draft_fasta) == ""


def test_builder_marks_sample_reference_as_ambiguous(tmp_path):
    draft_fasta, summary_json, _summary_tsv = run_builder(
        tmp_path,
        ">contig1\nAAAA\n>contig2\nCCCC\n",
        [
            [
                "S1",
                "megahit",
                "contig1",
                "refA",
                "99.0",
                "4",
                "4",
                "1",
                "4",
                "1",
                "4",
                "forward",
                "100.0",
                "0.0000",
                "refA:100.00",
                "yes",
                "yes",
            ],
            [
                "S1",
                "megahit",
                "contig2",
                "refB",
                "99.0",
                "4",
                "4",
                "1",
                "4",
                "1",
                "4",
                "forward",
                "96.0",
                "0.0000",
                "refB:96.00",
                "yes",
                "yes",
            ],
        ],
        ambiguity_bitscore_fraction=0.95,
    )

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["status"] == "ambiguous_hev_contigs"
    assert read_fasta_sequence(draft_fasta) == ""
