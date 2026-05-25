from __future__ import annotations

import csv
import importlib.util
import os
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


BUILD = load_module(
    "build_coordinate_presence_table", ROOT / "build_coordinate_presence_table.py"
)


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


def write_reference(
    path: pathlib.Path, genes: list[tuple[str, str]] | list[str]
) -> None:
    rows = [
        g if isinstance(g, tuple) else (g, "") for g in genes
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(REF_HEADER)
        for idx, (gene, orf) in enumerate(rows):
            writer.writerow(
                [
                    f"feat_{idx + 1}",
                    "CDS",
                    gene,
                    orf,
                    f"{gene} product",
                    "NC_TEST.1",
                    str(100 + idx * 200),
                    str(300 + idx * 200),
                    "+",
                    "100",
                ]
            )


def write_tsv(path: pathlib.Path, header: list[str], rows: list[list[str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def read_tsv(path: pathlib.Path) -> list[list[str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return [list(row) for row in csv.reader(handle, delimiter="\t")]


def test_collator_precedence(tmp_path, monkeypatch):
    reference = tmp_path / "ref.tsv"
    write_reference(reference, [("ORF1", "ORFa"), ("ORF2", "ORFb"), ("ORF3", "ORFc")])

    liftoff = tmp_path / "sampleA.liftoff.summary.tsv"
    write_tsv(
        liftoff,
        [
            "Sample", "Assembler", "gene_name", "status",
            "target_contig", "target_start", "target_end", "strand",
            "coverage", "sequence_identity",
            "extra_copy_number", "partial_mapping", "low_identity",
        ],
        [
            ["sampleA.megahit", "megahit", "ORF1", "full", "c1", "1", "300", "+", "0.95", "0.92", "0", "False", "False"],
            ["sampleA.megahit", "megahit", "ORF2", "partial", "c1", "301", "500", "+", "0.40", "0.85", "0", "True", "False"],
            ["sampleA.megahit", "megahit", "ORF3", "absent", "", "", "", "", "", "", "0", "False", "False"],
        ],
    )

    tblastn = tmp_path / "sampleA.tblastn.summary.tsv"
    write_tsv(
        tblastn,
        [
            "Sample", "Assembler", "gene_name", "status",
            "best_contig", "best_pct_identity", "best_e_value",
            "subject_cov_fraction", "subject_length",
            "consensus_start", "consensus_end", "consensus_span_nt",
            "n_hsps",
        ],
        [
            ["sampleA.megahit", "megahit", "ORF1", "full", "c1", "92.00", "1e-50", "0.95", "100", "1", "300", "300", "1"],
            ["sampleA.megahit", "megahit", "ORF2", "full", "c1", "85.00", "1e-30", "0.85", "100", "301", "600", "300", "1"],
            ["sampleA.megahit", "megahit", "ORF3", "partial", "c1", "60.00", "1e-10", "0.40", "100", "601", "720", "120", "1"],
        ],
    )

    synteny_feat = tmp_path / "sampleA.synteny.features.tsv"
    write_tsv(
        synteny_feat,
        [
            "Sample", "Assembler", "gene_name", "call",
            "primary_contig", "projected_start", "projected_end",
            "strand_vs_reference", "fraction_covered",
            "all_contigs", "split_across_contigs", "n_supporting_blocks",
        ],
        [
            ["sampleA.megahit", "megahit", "ORF1", "full", "c1", "1", "300", "+", "0.98", "c1", "no", "1"],
            ["sampleA.megahit", "megahit", "ORF2", "partial", "c1", "301", "500", "+", "0.40", "c1", "no", "1"],
            ["sampleA.megahit", "megahit", "ORF3", "absent", "", "", "", "", "0.000", "", "no", "0"],
        ],
    )

    synteny_sample = tmp_path / "sampleA.synteny.sample.tsv"
    write_tsv(
        synteny_sample,
        [
            "Sample", "Assembler", "Observed order", "Match reference order?",
            "Contigs spanning HEV", "Inversions", "Translocations",
            "Structural status", "N-gap runs (>=10bp)", "Notes",
        ],
        [
            ["sampleA.megahit", "megahit", "ORF1, ORF2", "yes", "1", "", "", "incomplete", "0", "absent: ORF3"],
        ],
    )

    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        BUILD.build_coordinate_presence_table(
            reference_features=str(reference),
            liftoff_paths=[str(liftoff)],
            tblastn_paths=[str(tblastn)],
            synteny_feature_paths=[str(synteny_feat)],
            synteny_sample_paths=[str(synteny_sample)],
            presence_tsv=str(tmp_path / "presence.tsv"),
            presence_detail_tsv=str(tmp_path / "detail.tsv"),
            gene_order_tsv=str(tmp_path / "order.tsv"),
            presence_multiqc_tsv=str(tmp_path / "presence.multiqc.tsv"),
            gene_order_multiqc_tsv=str(tmp_path / "order.multiqc.tsv"),
        )
    finally:
        os.chdir(cwd)

    presence_rows = read_tsv(tmp_path / "presence.tsv")
    # Column headers now include ORF labels appended to each gene name.
    assert presence_rows[0] == ["Sample", "ORF1/ORFa", "ORF2/ORFb", "ORF3/ORFc"]
    # Row 1 is the reference-length row.
    assert presence_rows[1][0].startswith("Reference (")
    assert presence_rows[1][1].endswith(" nt")
    # ORF1: Liftoff full → "F (NN nt)".
    # ORF2: Liftoff partial vs tBLASTn full → "F*t (NN nt)" (tBLASTn beats partial).
    # ORF3: Liftoff absent vs tBLASTn partial → "P*t (NN nt)".
    cell_orf1, cell_orf2, cell_orf3 = presence_rows[2][1], presence_rows[2][2], presence_rows[2][3]
    assert cell_orf1.startswith("F ") and "nt" in cell_orf1
    assert cell_orf2.startswith("F*t ") and "nt" in cell_orf2
    assert cell_orf3.startswith("P*t ") and "nt" in cell_orf3

    detail_rows = read_tsv(tmp_path / "detail.tsv")
    assert detail_rows[0][0:6] == [
        "Sample",
        "gene_name",
        "orf_label",
        "final_call",
        "final_source",
        "projected_length_nt",
    ]
    by_gene = {row[1]: row for row in detail_rows[1:]}
    assert by_gene["ORF1"][2] == "ORFa"
    assert by_gene["ORF1"][4] == "liftoff"
    assert int(by_gene["ORF1"][5]) > 0
    assert by_gene["ORF2"][4] == "tblastn"
    assert by_gene["ORF3"][4] == "tblastn"

    order_rows = read_tsv(tmp_path / "order.tsv")
    assert order_rows[1][0] == "sampleA.megahit"
    # Observed order now derives from the final call (ORF3 was rescued by tBLASTn,
    # so it should appear in the order with its ORF label).
    assert "ORF1/ORFa" in order_rows[1][1]
    assert "ORF3/ORFc" in order_rows[1][1]
    assert order_rows[1][6] == "collinear"
    assert order_rows[1][8] == ""
