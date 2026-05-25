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


BUILD = load_module(
    "build_feature_presence_table", ROOT / "build_feature_presence_table.py"
)


REFERENCE_HEADER = [
    "feature_id",
    "feature_type",
    "gene_name",
    "product",
    "accession",
    "start",
    "end",
    "strand",
    "length_aa",
]


def write_reference_features(path: pathlib.Path, genes: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(REFERENCE_HEADER)
        for index, gene in enumerate(genes):
            writer.writerow(
                [
                    f"feat_{index + 1}",
                    "CDS",
                    gene,
                    f"{gene} product",
                    "NC_TEST.1",
                    str(100 + index * 200),
                    str(200 + index * 200),
                    "+",
                    "100",
                ]
            )


def write_gff(path: pathlib.Path, cds_attributes: list[str]) -> None:
    lines = ["##gff-version 3"]
    for index, attrs in enumerate(cds_attributes):
        lines.append(
            "\t".join(
                [
                    "contig_1",
                    "Prokka",
                    "CDS",
                    str(100 + index * 300),
                    str(300 + index * 300),
                    ".",
                    "+",
                    "0",
                    attrs,
                ]
            )
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_tsv(path: pathlib.Path) -> list[list[str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return [list(row) for row in csv.reader(handle, delimiter="\t")]


def test_presence_matrix_marks_only_matches(tmp_path):
    reference = tmp_path / "reference.tsv"
    write_reference_features(reference, ["ORF1", "ORF2", "ORF3"])

    gff_all = tmp_path / "sampleA.megahit.gff"
    write_gff(
        gff_all,
        [
            "ID=cds_1;gene=ORF1;product=non-structural polyprotein",
            "ID=cds_2;gene=ORF2;product=capsid protein",
            "ID=cds_3;gene=ORF3;product=small phosphoprotein",
        ],
    )

    gff_partial = tmp_path / "sampleB.megahit.gff"
    write_gff(
        gff_partial,
        [
            "ID=cds_1;gene=ORF1;product=non-structural polyprotein",
            "ID=cds_2;product=hypothetical protein",
        ],
    )

    presence = tmp_path / "presence.tsv"
    presence_mqc = tmp_path / "presence.multiqc.tsv"
    per_sample = tmp_path / "summary.tsv"
    per_sample_mqc = tmp_path / "summary.multiqc.tsv"

    rc = BUILD.build_feature_presence_table(
        reference_features=str(reference),
        gff_paths=[str(gff_all), str(gff_partial)],
        presence_tsv=str(presence),
        presence_multiqc_tsv=str(presence_mqc),
        per_sample_tsv=str(per_sample),
        per_sample_multiqc_tsv=str(per_sample_mqc),
        match_mode="gene_name",
    )
    assert rc == 0

    rows = read_tsv(presence)
    assert rows[0] == ["Sample", "ORF1", "ORF2", "ORF3"]
    by_sample = {row[0]: row[1:] for row in rows[1:]}
    assert by_sample["sampleA.megahit"] == ["X", "X", "X"]
    assert by_sample["sampleB.megahit"] == ["X", "", ""]

    assert read_tsv(presence_mqc) == rows

    summary_rows = read_tsv(per_sample)
    header = summary_rows[0]
    assert header[0] == "Sample"
    assert "Matched HEV-C1 features" in header
    matched_idx = header.index("Matched HEV-C1 features")
    missing_idx = header.index("Missing HEV-C1 features")
    extras_idx = header.index("Extra (non-HEV-C1) CDS")
    summary_by_sample = {row[0]: row for row in summary_rows[1:]}
    assert summary_by_sample["sampleA.megahit"][matched_idx] == "3"
    assert summary_by_sample["sampleA.megahit"][missing_idx] == ""
    assert summary_by_sample["sampleB.megahit"][matched_idx] == "1"
    assert summary_by_sample["sampleB.megahit"][missing_idx] == "ORF2; ORF3"
    assert int(summary_by_sample["sampleB.megahit"][extras_idx]) >= 1


def test_case_insensitive_gene_label_match(tmp_path):
    reference = tmp_path / "reference.tsv"
    write_reference_features(reference, ["ORF1"])
    gff = tmp_path / "sampleC.metaspades.gff"
    write_gff(gff, ["ID=cds_1;gene=orf1;product=non-structural polyprotein"])

    presence = tmp_path / "presence.tsv"
    presence_mqc = tmp_path / "presence.multiqc.tsv"
    per_sample = tmp_path / "summary.tsv"
    per_sample_mqc = tmp_path / "summary.multiqc.tsv"

    BUILD.build_feature_presence_table(
        reference_features=str(reference),
        gff_paths=[str(gff)],
        presence_tsv=str(presence),
        presence_multiqc_tsv=str(presence_mqc),
        per_sample_tsv=str(per_sample),
        per_sample_multiqc_tsv=str(per_sample_mqc),
        match_mode="gene_name",
    )
    rows = read_tsv(presence)
    assert rows[1] == ["sampleC.metaspades", "X"]


def test_matches_via_prokka_inference_attribute(tmp_path):
    reference = tmp_path / "reference.tsv"
    write_reference_features(reference, ["D1R26_gp1", "D1R26_gp5"])
    gff = tmp_path / "sampleE.metaspades.gff"
    write_gff(
        gff,
        [
            "ID=cds_1;inference=ab initio prediction:Prodigal:002006,similar to AA sequence:hev_c1_reference.proteins.faa:D1R26_gp1;product=polyprotein",
            "ID=cds_2;inference=ab initio prediction:Prodigal:002006,similar to AA sequence:hev_c1_reference.proteins.faa:D1R26_gp5;product=capsid protein",
        ],
    )

    presence = tmp_path / "presence.tsv"
    presence_mqc = tmp_path / "presence.multiqc.tsv"
    per_sample = tmp_path / "summary.tsv"
    per_sample_mqc = tmp_path / "summary.multiqc.tsv"

    BUILD.build_feature_presence_table(
        reference_features=str(reference),
        gff_paths=[str(gff)],
        presence_tsv=str(presence),
        presence_multiqc_tsv=str(presence_mqc),
        per_sample_tsv=str(per_sample),
        per_sample_multiqc_tsv=str(per_sample_mqc),
        match_mode="gene_name",
    )
    rows = read_tsv(presence)
    assert rows[0] == ["Sample", "D1R26_gp1", "D1R26_gp5"]
    assert rows[1] == ["sampleE.metaspades", "X", "X"]


def test_falls_back_to_product_when_gene_missing(tmp_path):
    reference = tmp_path / "reference.tsv"
    write_reference_features(reference, ["ORF1"])
    gff = tmp_path / "sampleD.megahit.gff"
    write_gff(gff, ["ID=cds_1;product=ORF1"])

    presence = tmp_path / "presence.tsv"
    presence_mqc = tmp_path / "presence.multiqc.tsv"
    per_sample = tmp_path / "summary.tsv"
    per_sample_mqc = tmp_path / "summary.multiqc.tsv"

    BUILD.build_feature_presence_table(
        reference_features=str(reference),
        gff_paths=[str(gff)],
        presence_tsv=str(presence),
        presence_multiqc_tsv=str(presence_mqc),
        per_sample_tsv=str(per_sample),
        per_sample_multiqc_tsv=str(per_sample_mqc),
        match_mode="gene_name",
    )
    rows = read_tsv(presence)
    assert rows[1] == ["sampleD.megahit", "X"]
