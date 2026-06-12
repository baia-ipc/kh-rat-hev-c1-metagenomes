#!/usr/bin/env python3
"""
Convert a curated viral GFF3 annotation into an NCBI 5-column feature table.

Final step of submission preparation: emits one `>Feature <seqid>` block per
sequence with gene/CDS/mat_peptide/UTR features in NCBI `.tbl` format, carrying
`gene`, `locus_tag`, `product`, `transl_table`, and (from GFF phase) `codon_start`
qualifiers. Partial CDS ends are marked with `<`/`>` from `partial_start` /
`partial_end` attributes, which is how 5'-truncated ORFs are submitted with the
correct reading frame.

Expected upstream: a per-sample GFF whose CDS features already carry the right
phase (codon_start) and partial flags, and whose accessory ORFs have been
curated (kept only when they translate cleanly and resemble the reference).
"""

import argparse
import re
from collections import defaultdict
from urllib.parse import unquote


def parse_attributes(attr_string):
    attrs = {}
    for item in attr_string.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = unquote(value)
        elif " " in item:
            key, value = item.split(" ", 1)
            attrs[key] = unquote(value.strip('"'))
    return attrs


def clean_value(value):
    if value is None:
        return None
    value = value.strip()
    value = re.sub(r"\s+", " ", value)
    return value if value else None


def ncbi_location(start, end, strand, partial_start=False, partial_end=False):
    """
    NCBI feature table uses start < end for plus strand,
    and start > end for minus strand.
    """
    s = str(start)
    e = str(end)

    if strand == "+":
        if partial_start:
            s = "<" + s
        if partial_end:
            e = ">" + e
        return s, e

    if strand == "-":
        # Reverse order for complement location.
        s = str(end)
        e = str(start)
        if partial_end:
            s = ">" + s
        if partial_start:
            e = "<" + e
        return s, e

    # Unknown/no strand: keep normal order.
    return s, e


def write_feature(out, start, end, key):
    out.write(f"{start}\t{end}\t{key}\n")


def write_qualifier(out, key, value):
    if value is not None and value != "":
        out.write(f"\t\t\t{key}\t{value}\n")


def main():
    parser = argparse.ArgumentParser(
        description="Convert simple viral GFF3 annotations to NCBI 5-column feature table."
    )
    parser.add_argument("gff3", help="Input GFF3 file")
    parser.add_argument("-o", "--output", required=True, help="Output NCBI .tbl file")
    parser.add_argument(
        "--transl-table",
        default="1",
        help="NCBI genetic code table for CDS features. Default: 1",
    )
    parser.add_argument(
        "--locus-tag-prefix",
        default=None,
        help="Optional locus_tag prefix, e.g. VIRUS001",
    )
    parser.add_argument(
        "--include-gene-features",
        action="store_true",
        help="Write separate gene features before CDS features when gene name is available.",
    )
    args = parser.parse_args()

    features_by_seqid = defaultdict(list)

    with open(args.gff3, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue

            seqid, source, ftype, start, end, score, strand, phase, attr = fields
            start = int(start)
            end = int(end)
            attrs = parse_attributes(attr)

            # Keep common viral submission features.
            if ftype not in {
                "gene",
                "CDS",
                "mat_peptide",
                "mature_protein_region",
                "misc_feature",
                "region",
                "5UTR",
                "3UTR",
                "five_prime_UTR",
                "three_prime_UTR",
            }:
                continue

            features_by_seqid[seqid].append(
                {
                    "seqid": seqid,
                    "type": ftype,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "phase": phase,
                    "attrs": attrs,
                }
            )

    with open(args.output, "w", encoding="utf-8", newline="\n") as out:
        for seqid in sorted(features_by_seqid):
            out.write(f">Feature {seqid}\n")

            counter = 1

            for feat in sorted(features_by_seqid[seqid], key=lambda x: (x["start"], x["end"], x["type"])):
                ftype = feat["type"]
                attrs = feat["attrs"]

                gene = clean_value(
                    attrs.get("gene")
                    or attrs.get("Name")
                    or attrs.get("gene_name")
                )

                product = clean_value(
                    attrs.get("product")
                    or attrs.get("protein")
                    or attrs.get("description")
                )

                note = clean_value(attrs.get("note") or attrs.get("Note"))
                locus_tag = clean_value(attrs.get("locus_tag"))

                if args.locus_tag_prefix and not locus_tag:
                    locus_tag = f"{args.locus_tag_prefix}_{counter:05d}"

                partial_start = attrs.get("partial_start", "").lower() in {"true", "1", "yes"}
                partial_end = attrs.get("partial_end", "").lower() in {"true", "1", "yes"}

                tbl_start, tbl_end = ncbi_location(
                    feat["start"],
                    feat["end"],
                    feat["strand"],
                    partial_start=partial_start,
                    partial_end=partial_end,
                )

                # Normalize feature names.
                if ftype in {"5UTR", "five_prime_UTR"}:
                    out_type = "5'UTR"
                elif ftype in {"3UTR", "three_prime_UTR"}:
                    out_type = "3'UTR"
                elif ftype == "mature_protein_region":
                    out_type = "mat_peptide"
                else:
                    out_type = ftype

                # Optionally write gene feature before CDS.
                if ftype == "CDS" and args.include_gene_features and gene:
                    write_feature(out, tbl_start, tbl_end, "gene")
                    write_qualifier(out, "gene", gene)
                    if locus_tag:
                        write_qualifier(out, "locus_tag", locus_tag)

                # CDS must have product.
                if ftype == "CDS" and not product:
                    product = "hypothetical protein"

                write_feature(out, tbl_start, tbl_end, out_type)

                if gene:
                    write_qualifier(out, "gene", gene)

                if locus_tag:
                    write_qualifier(out, "locus_tag", locus_tag)

                if ftype == "CDS":
                    write_qualifier(out, "product", product)
                    write_qualifier(out, "transl_table", args.transl_table)

                    # Optional: add codon_start if phase is defined.
                    # GFF3 phase is 0,1,2; GenBank codon_start is 1,2,3.
                    if feat["phase"] in {"0", "1", "2"}:
                        codon_start = str(int(feat["phase"]) + 1)
                        write_qualifier(out, "codon_start", codon_start)

                elif out_type == "mat_peptide":
                    if product:
                        write_qualifier(out, "product", product)
                    elif note:
                        write_qualifier(out, "note", note)

                else:
                    if product and out_type not in {"gene"}:
                        write_qualifier(out, "product", product)
                    if note:
                        write_qualifier(out, "note", note)

                counter += 1


if __name__ == "__main__":
    main()
