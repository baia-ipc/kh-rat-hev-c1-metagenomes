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


BUILD = load_module("build_final_gff", ROOT / "build_final_gff.py")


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


def write_reference(path: pathlib.Path, rows: list[tuple[str, str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(REF_HEADER)
        for idx, (gene, orf, product) in enumerate(rows):
            writer.writerow(
                [
                    f"feat_{idx + 1}",
                    "CDS",
                    gene,
                    orf,
                    product,
                    "NC_TEST.1",
                    str(100 + idx * 200),
                    str(300 + idx * 200),
                    "+",
                    "100",
                ]
            )


def write_liftoff(path: pathlib.Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "##sequence-region contig_1 1 7000",
                "\t".join(
                    [
                        "contig_1",
                        "Liftoff",
                        "gene",
                        "10",
                        "5000",
                        ".",
                        "+",
                        ".",
                        "ID=gene-D1R26_gp1;Name=D1R26_gp1;gene=D1R26_gp1;locus_tag=D1R26_gp1;coverage=0.99;sequence_ID=0.92",
                    ]
                ),
                "\t".join(
                    [
                        "contig_1",
                        "Liftoff",
                        "CDS",
                        "10",
                        "5000",
                        ".",
                        "+",
                        "0",
                        "ID=cds-D1R26_gp1;Parent=gene-D1R26_gp1;Name=D1R26_gp1;gene=D1R26_gp1;product=polyprotein;locus_tag=D1R26_gp1",
                    ]
                ),
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def write_tblastn_hits(path: pathlib.Path) -> None:
    path.write_text(
        "\n".join(
            [
                # ORF2 rescue: gp5 (capsid)
                "\t".join(
                    [
                        "D1R26_gp5",
                        "contig_1",
                        "92.00",
                        "100",
                        "5",
                        "0",
                        "1",
                        "100",
                        "5000",
                        "5300",
                        "1e-50",
                        "300",
                        "100",
                        "7000",
                    ]
                )
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def write_liftoff_summary(
    path: pathlib.Path, rows: list[tuple[str, str]]
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "gene_name",
                "status",
                "target_contig",
                "target_start",
                "target_end",
                "strand",
                "coverage",
                "sequence_identity",
                "extra_copy_number",
                "partial_mapping",
                "low_identity",
            ]
        )
        for gene, status in rows:
            writer.writerow(
                [
                    "sampleA.megahit",
                    "megahit",
                    gene,
                    status,
                    "contig_1",
                    "10",
                    "5000",
                    "+",
                    "0.95",
                    "0.92",
                    "0",
                    "False",
                    "False",
                ]
            )


def write_tblastn_summary(path: pathlib.Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "gene_name",
                "status",
                "best_contig",
                "best_pct_identity",
                "best_e_value",
                "subject_cov_fraction",
                "subject_length",
                "n_hsps",
            ]
        )
        # D1R26_gp1 already in liftoff → skipped
        writer.writerow(
            ["sampleA.megahit", "megahit", "D1R26_gp1", "full", "contig_1", "92.00", "1e-50", "0.95", "100", "1"]
        )
        # D1R26_gp5 absent from liftoff → should be rescued
        writer.writerow(
            ["sampleA.megahit", "megahit", "D1R26_gp5", "full", "contig_1", "92.00", "1e-50", "0.95", "100", "1"]
        )


def test_final_gff_merges_liftoff_and_tblastn(tmp_path):
    reference = tmp_path / "ref.tsv"
    write_reference(
        reference,
        [
            ("D1R26_gp1", "ORF1", "polyprotein"),
            ("D1R26_gp5", "ORF2", "capsid protein"),
        ],
    )
    liftoff = tmp_path / "liftoff.gff"
    write_liftoff(liftoff)
    liftoff_summary = tmp_path / "liftoff.summary.tsv"
    # gp1 is lifted at "full" by Liftoff; gp5 absent (only tBLASTn rescues it).
    write_liftoff_summary(
        liftoff_summary,
        [
            ("D1R26_gp1", "full"),
            ("D1R26_gp5", "absent"),
        ],
    )
    hits = tmp_path / "tblastn.tsv"
    write_tblastn_hits(hits)
    summary = tmp_path / "tblastn.summary.tsv"
    write_tblastn_summary(summary)
    consensus = tmp_path / "consensus.fasta"
    consensus.write_text(">contig_1\n" + ("A" * 7000) + "\n", encoding="utf-8")
    output = tmp_path / "final.gff"

    BUILD.build_final_gff(
        sample="sampleA",
        assembler="megahit",
        liftoff_gff=str(liftoff),
        liftoff_summary=str(liftoff_summary),
        tblastn_hits=str(hits),
        tblastn_summary=str(summary),
        reference_features=str(reference),
        consensus_fasta=str(consensus),
        output_gff=str(output),
        tblastn_min_cov=0.30,
        tblastn_min_identity=50.0,
    )

    lines = output.read_text(encoding="utf-8").splitlines()
    body_lines = [line for line in lines if line and not line.startswith("#")]
    by_gene = {}
    for line in body_lines:
        fields = line.split("\t")
        attrs = {kv.split("=", 1)[0]: kv.split("=", 1)[1] for kv in fields[8].split(";") if "=" in kv}
        gene = attrs.get("gene") or attrs.get("Name") or attrs.get("locus_tag") or ""
        if fields[2] == "CDS" and gene:
            by_gene[gene] = (fields[1], attrs)

    # gp1 was Liftoff-full → column 2 stays 'Liftoff'.
    assert by_gene["D1R26_gp1"][0] == "Liftoff"
    assert by_gene["D1R26_gp1"][1].get("note") == "ORF1"
    # gp5 was Liftoff-absent + tBLASTn-full → column 2 switches to 'tblastn'.
    assert by_gene["D1R26_gp5"][0] == "tblastn"
    assert by_gene["D1R26_gp5"][1].get("note") == "ORF2"

    body = output.read_text(encoding="utf-8")
    assert "source_evidence=liftoff" in body
    assert "source_evidence=tblastn" in body
    assert "##sequence-region contig_1 1 7000" in body


def test_final_gff_upgrades_source_when_matrix_picks_tblastn(tmp_path):
    """Liftoff lifted gp1 but only at 'partial'; tBLASTn is 'full' → column 2 = tblastn."""
    reference = tmp_path / "ref.tsv"
    write_reference(reference, [("D1R26_gp1", "ORF1", "polyprotein")])
    liftoff = tmp_path / "liftoff.gff"
    write_liftoff(liftoff)
    liftoff_summary = tmp_path / "liftoff.summary.tsv"
    write_liftoff_summary(liftoff_summary, [("D1R26_gp1", "partial")])
    hits = tmp_path / "tblastn.tsv"
    hits.write_text("", encoding="utf-8")
    summary = tmp_path / "tblastn.summary.tsv"
    with summary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Sample",
                "Assembler",
                "gene_name",
                "status",
                "best_contig",
                "best_pct_identity",
                "best_e_value",
                "subject_cov_fraction",
                "subject_length",
                "n_hsps",
            ]
        )
        writer.writerow(
            [
                "sampleA.megahit",
                "megahit",
                "D1R26_gp1",
                "full",
                "contig_1",
                "92.00",
                "1e-50",
                "0.95",
                "100",
                "1",
            ]
        )
    output = tmp_path / "final.gff"
    BUILD.build_final_gff(
        sample="sampleA",
        assembler="megahit",
        liftoff_gff=str(liftoff),
        liftoff_summary=str(liftoff_summary),
        tblastn_hits=str(hits),
        tblastn_summary=str(summary),
        reference_features=str(reference),
        consensus_fasta=None,
        output_gff=str(output),
        tblastn_min_cov=0.30,
        tblastn_min_identity=50.0,
    )
    lines = output.read_text(encoding="utf-8").splitlines()
    cds_line = next(line for line in lines if not line.startswith("#") and line.split("\t")[2] == "CDS")
    fields = cds_line.split("\t")
    # Column 2 is the GFF source. tBLASTn upgraded the call → tblastn here, not Liftoff.
    assert fields[1] == "tblastn"
    assert "source_evidence=tblastn" in fields[8]
