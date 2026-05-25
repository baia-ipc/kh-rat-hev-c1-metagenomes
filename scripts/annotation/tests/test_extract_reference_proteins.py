from __future__ import annotations

import csv
import importlib.util
import pathlib
import sys
import textwrap

import pytest

pytest.importorskip("Bio")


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


EXTRACT = load_module(
    "extract_reference_proteins", ROOT / "extract_reference_proteins.py"
)


MINIMAL_GENBANK = textwrap.dedent(
    """\
    LOCUS       TEST001                  120 bp    RNA     linear   VRL 01-JAN-2020
    DEFINITION  Synthetic test record.
    ACCESSION   TEST001
    VERSION     TEST001.1
    FEATURES             Location/Qualifiers
         source          1..120
                         /organism="Test virus"
         CDS             1..60
                         /gene="ORF1"
                         /product="non-structural polyprotein"
                         /translation="MAAAAAAAAAAAAAAAAAAA"
         CDS             61..120
                         /gene="ORF2"
                         /product="capsid protein"
                         /translation="MGGGGGGGGGGGGGGGGGGG"
    ORIGIN
            1 atggctgctg ctgctgctgc tgctgctgct gctgctgctg ctgctgctgc tgctgctgct
           61 atgggtggtg gtggtggtgg tggtggtggt ggtggtggtg gtggtggtgg tggtggtggt
    //
    """
)


def test_extracts_genes_and_writes_outputs(tmp_path):
    gb_path = tmp_path / "test.gb"
    gb_path.write_text(MINIMAL_GENBANK, encoding="utf-8")
    proteins_faa = tmp_path / "proteins.faa"
    features_tsv = tmp_path / "features.tsv"

    rc = EXTRACT.extract_reference_proteins(
        genbank_path=str(gb_path),
        proteins_faa=str(proteins_faa),
        features_tsv=str(features_tsv),
        include_mat_peptide=False,
    )
    assert rc == 0

    faa = proteins_faa.read_text(encoding="utf-8")
    assert faa.startswith(">ORF1 ")
    assert "\n>ORF2 " in faa
    assert "MAAAA" in faa
    assert "MGGGG" in faa

    with features_tsv.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["gene_name"] for row in rows] == ["ORF1", "ORF2"]
    assert rows[0]["feature_type"] == "CDS"
    assert rows[0]["start"] == "1"
    assert rows[0]["end"] == "60"
    assert rows[0]["strand"] == "+"
