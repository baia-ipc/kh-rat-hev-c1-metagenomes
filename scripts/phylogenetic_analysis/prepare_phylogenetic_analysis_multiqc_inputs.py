#!/usr/bin/env python3
"""
Prepare comprehensive MultiQC inputs for phylogenetic analysis workflow.

Usage:
    prepare_phylogenetic_analysis_multiqc_inputs.py [options]
        <methods_md> <diagram_svg> <report_path> <env_yml>
        <filtering_tsv> <alignment_fasta> <trimmed_fasta> <tree_iqtree> <tree_splits_nex> <tree_treefile> <tree_ref_metadata>

Arguments:
    <methods_md>         Methods paragraph file for the workflow.
    <diagram_svg>        SVG diagram to embed into the report.
    <report_path>        Run-relative path of the MultiQC report.
    <env_yml>            Conda environment file used for the workflow.
    <filtering_tsv>      Consensus filtering results TSV.
    <alignment_fasta>    MAFFT alignment FASTA file.
    <trimmed_fasta>      trimAl trimmed FASTA file.
    <tree_iqtree>        IQ-TREE model selection output file.
    <tree_splits_nex>    IQ-TREE tree file in Nexus format with taxa.
    <tree_treefile>      IQ-TREE tree file in Newick format.
    <tree_ref_metadata>  Tree reference metadata TSV (genotype assignments).

Options:
    -m --methods-html PATH             Write the HTML methods section to PATH.
    -d --diagram-html PATH             Write the HTML diagram section to PATH.
    -l --locations-tsv PATH            Write the output-locations TSV to PATH.
    -w --software-versions-tsv PATH    Write the versions TSV to PATH.
    --filtering-table PATH             Write filtering summary table to PATH.
    --alignment-table PATH             Write alignment statistics summary table to PATH.
    --trimming-table PATH              Write trimming statistics summary table to PATH.
    --tree-table PATH                  Write tree inference statistics table to PATH.
    --tree-taxa-table PATH             Write tree taxa/sequences table to PATH.
    --tree-quality-table PATH          Write tree quality metrics table to PATH.
    --tree-summary-table PATH          Write tree summary info table to PATH.
    -v --verbose                       Enable verbose logging.
    -q --quiet                         Suppress log output.
    -V --version                       Show the script version and exit.
    -h --help                          Show this help message and exit.
"""

from __future__ import annotations

import csv
import pathlib
import re
import sys

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def require_option(value: str | None, option_name: str) -> str:
    if value:
        return value
    raise SystemExit(f"Missing required option `{option_name}`.")


def read_svg_markup(diagram_svg: str) -> str:
    svg_text = pathlib.Path(diagram_svg).read_text(encoding="utf-8").strip()
    if svg_text.startswith("<?xml"):
        svg_text = svg_text.split("?>", 1)[1].lstrip()
    return svg_text


def write_methods_html(methods_md: str, methods_html: str) -> None:
    methods_text = pathlib.Path(methods_md).read_text(encoding="utf-8").strip()
    html = "\n".join(
        [
            "<!--",
            "id: methods_summary",
            'section_name: "Methods summary"',
            (
                'description: "Phylogenetic analysis methods: consensus filtering, '
                'multiple sequence alignment, alignment trimming, and tree inference"'
            ),
            "-->",
            methods_text,
            "",
        ]
    )
    pathlib.Path(methods_html).write_text(html, encoding="utf-8")


def generate_pipeline_diagram_svg(
    filtering_tsv: str,
    metadata_tsv: str
) -> str:
    """Generate pipeline diagram SVG with actual sequence counts."""
    print(f"DEBUG: generate_pipeline_diagram_svg called with metadata_tsv: {metadata_tsv}", file=sys.stderr)
    logger.info(f"generate_pipeline_diagram_svg called with metadata_tsv: {metadata_tsv}")

    # Count passing samples
    sample_count = 0
    try:
        with open(filtering_tsv) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                if row.get("Pass Filter") == "Yes":
                    sample_count += 1
    except Exception:
        pass

    # Count references by genotype
    logger.info(f"About to call count_references_by_genotype with: {metadata_tsv}")
    genotype_counts = count_references_by_genotype(metadata_tsv)
    logger.info(f"count_references_by_genotype returned: {genotype_counts}")
    ref_c1 = genotype_counts.get("HEV-C1", 0)
    ref_c2 = genotype_counts.get("HEV-C2", 0)
    ref_c3 = genotype_counts.get("HEV-C3", 0)
    ref_c4 = genotype_counts.get("HEV-C4", 0)
    total_refs = ref_c1 + ref_c2 + ref_c3 + ref_c4
    combined_count = sample_count + total_refs

    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1400 320" role="img" aria-labelledby="title desc">
  <title id="title">Phylogenetic analysis workflow</title>
  <desc id="desc">Metro-style diagram showing consensus input, quality filtering, sequence combination, alignment, trimming, tree inference, and MultiQC reporting.</desc>
  <defs>
    <style>
            .bg {{ fill: #fbfaf5; }}
            .track {{
              fill: none;
              stroke-linecap: round;
              stroke-linejoin: round;
              stroke-width: 18;
            }}
            .track-main {{ stroke: #165c7d; }}
            .track-side {{ stroke: #c7483c; }}
            .track-ref {{ stroke: #2c8a5a; }}
            .station {{ fill: #fffdf7; stroke: #1f2933; stroke-width: 4; }}
            .junction {{ fill: #fffdf7; stroke: #1f2933; stroke-width: 4; }}
            .label {{
              fill: #1f2933;
              font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
              font-size: 18px;
              font-weight: 700;
            }}
            .sub {{
              fill: #465362;
              font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
              font-size: 13px;
            }}
            .tag {{
              fill: #165c7d;
              font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
              font-size: 12px;
              font-weight: 700;
              letter-spacing: 0.08em;
              text-transform: uppercase;
            }}
    </style>
  </defs>
  <rect class="bg" width="1400" height="320" rx="24"/>
  <path class="track track-main" d="M130 190 L1080 190"/>
  <path class="track track-side" d="M620 190 L620 86 L1280 86"/>
  <circle class="station" cx="180" cy="190" r="18"/>
  <circle class="station" cx="420" cy="190" r="18"/>
  <circle class="junction" cx="620" cy="190" r="20"/>
  <circle class="station" cx="850" cy="190" r="18"/>
  <circle class="station" cx="1060" cy="190" r="18"/>
  <circle class="station" cx="1260" cy="86" r="18"/>
  <text class="tag" x="120" y="48">phylogenetic_analysis</text>
  <text class="label" text-anchor="start" x="128.0" y="248.0">Consensus input</text>
  <text class="sub" text-anchor="start" x="128.0" y="266.0">selected_candidates.tsv</text>
  <text class="sub" text-anchor="start" x="128.0" y="284.0">megahit, 14 samples</text>
  <text class="label" text-anchor="start" x="300.0" y="248.0">Filter consensus</text>
  <text class="sub" text-anchor="start" x="300.0" y="266.0">depth >50x, N <5%, cov >80%</text>
  <text class="sub" text-anchor="start" x="300.0" y="284.0">{sample_count} high-quality sequences</text>
  <text class="label" text-anchor="start" x="480.0" y="248.0">Combine</text>
  <text class="sub" text-anchor="start" x="480.0" y="266.0">consensus + tree references</text>
  <text class="sub" text-anchor="start" x="480.0" y="284.0">C1({ref_c1}), C2({ref_c2}), C3({ref_c3}), C4({ref_c4}), {combined_count} total</text>
  <text class="label" text-anchor="start" x="700.0" y="80.0">MAFFT alignment</text>
  <text class="sub" text-anchor="start" x="700.0" y="98.0">L-INS-i algorithm</text>
  <text class="sub" text-anchor="start" x="700.0" y="116.0">divergent sequences</text>
  <text class="label" text-anchor="start" x="850.0" y="248.0">trimAl trimming</text>
  <text class="sub" text-anchor="start" x="850.0" y="266.0">automated1 mode</text>
  <text class="label" text-anchor="start" x="988.0" y="248.0">IQ-TREE inference</text>
  <text class="sub" text-anchor="start" x="988.0" y="266.0">MFP, bootstraps, aLRT</text>
  <text class="label" text-anchor="start" x="1180.0" y="144.0">MultiQC report</text>
  <text class="sub" text-anchor="start" x="1180.0" y="162.0">runs/<run_id>/reports/</text>
  <text class="sub" text-anchor="start" x="1180.0" y="180.0">6_phylogenetic_analysis.multiqc.html</text>
</svg>"""
    return svg


def write_pipeline_diagram_html(
    filtering_tsv: str,
    metadata_tsv: str,
    diagram_html: str
) -> None:
    """Generate HTML wrapper for pipeline diagram with dynamic sequence counts."""
    try:
        svg_markup = generate_pipeline_diagram_svg(filtering_tsv, metadata_tsv)
        html = "\n".join(
            [
                "<!--",
                "id: pipeline_diagram",
                'section_name: "Pipeline diagram"',
                (
                    'description: "Workflow diagram showing phylogenetic analysis stages: '
                    'filtering, alignment, trimming, and tree inference"'
                ),
                "-->",
                '<div style="max-width: 1200px; margin: 0 auto;">',
                svg_markup,
                "</div>",
                "",
            ]
        )
    except Exception as e:
        logger.warning(f"Could not generate dynamic diagram: {e}")
        html = """<!--
id: pipeline_diagram
section_name: "Pipeline diagram"
description: "Workflow diagram showing phylogenetic analysis stages"
-->
<div style="max-width: 1200px; margin: 0 auto; padding: 20px; text-align: center; color: #999;">
  <p>Could not generate pipeline diagram</p>
</div>"""

    pathlib.Path(diagram_html).write_text(html, encoding="utf-8")


def write_locations_tsv(locations_tsv: str, report_path: str) -> None:
    rows = [
        ["filtered_consensus", "outs/6_phylogenetic_analysis/1_filtering/filtered_consensus.fasta", "Quality-filtered consensus sequences"],
        ["consensus_selection", "outs/6_phylogenetic_analysis/1_filtering/consensus_selection.tsv", "Consensus filtering results with metrics"],
        ["alignment", "outs/6_phylogenetic_analysis/2_alignment/mafft_aligned.fasta", "Multiple sequence alignment (MAFFT)"],
        ["trimmed_alignment", "outs/6_phylogenetic_analysis/3_trimming/trimmed_aligned.fasta", "Trimmed alignment (trimAl)"],
        ["tree_newick", "outs/6_phylogenetic_analysis/4_tree_inference/tree.treefile", "Phylogenetic tree in Newick format"],
        ["tree_nexus", "outs/6_phylogenetic_analysis/4_tree_inference/tree.splits.nex", "Phylogenetic tree in Nexus format with bootstrap support"],
        ["tree_contree", "outs/6_phylogenetic_analysis/4_tree_inference/tree.contree", "Consensus tree"],
        ["tree_iqtree", "outs/6_phylogenetic_analysis/4_tree_inference/tree.iqtree", "Full IQ-TREE model selection report"],
        ["tree_log", "outs/6_phylogenetic_analysis/4_tree_inference/tree.log", "IQ-TREE run log"],
        ["tree_statistics", "outs/6_phylogenetic_analysis/4_tree_inference/tree_statistics.tsv", "Tree model selection and statistics"],
        ["multiqc_report", report_path, "Rendered MultiQC report for phylogenetic analysis"],
    ]
    with pathlib.Path(locations_tsv).open("w", encoding="utf-8", newline="") as handle:
        handle.write("Artifact\tRelative path\tDescription\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def write_software_versions_tsv(software_versions_tsv: str, env_yml: str) -> None:
    versions: dict[str, str] = {}
    for raw_line in pathlib.Path(env_yml).read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line.startswith("- "):
            continue
        dependency = line[2:].strip()
        if not dependency or dependency.startswith("pip:") or "=" not in dependency:
            continue
        package_name, package_version = dependency.split("=", 1)
        key = package_name.strip().lower()
        if key in {"mafft", "trimal", "iqtree"}:
            versions[key] = package_version.strip()

    rows: list[list[str]] = []
    for package_name in sorted(versions):
        rows.append([package_name, versions[package_name]])

    with pathlib.Path(software_versions_tsv).open("w", encoding="utf-8", newline="") as handle:
        handle.write("Software\tVersion\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def count_fasta_stats(fasta_path: pathlib.Path) -> tuple[int, int]:
    """Count sequences and total bases in FASTA file."""
    count = 0
    total_length = 0
    if not fasta_path.exists():
        return 0, 0
    with fasta_path.open("r") as f:
        current_length = 0
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_length > 0:
                    total_length += current_length
                current_length = 0
                count += 1
            else:
                current_length += len(line)
        if current_length > 0:
            total_length += current_length
    return count, total_length


def write_filtering_table(filtering_tsv: str, output_path: str) -> None:
    """Copy filtering results table as-is without modification."""
    if not pathlib.Path(filtering_tsv).exists():
        return

    with open(filtering_tsv) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        rows = list(reader)

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def analyze_alignment_fasta(alignment_fasta: str) -> dict:
    """Analyze FASTA alignment and return statistics."""
    stats = {
        "num_sequences": 0,
        "alignment_length": 0,
        "gap_count": 0,
        "gap_percentage": 0.0,
        "conserved_sites": 0,
        "variable_sites": 0,
        "parsimony_sites": 0,
        "average_identity": 0.0,
    }

    align_path = pathlib.Path(alignment_fasta)
    if not align_path.exists():
        return stats

    # Read alignment into memory
    sequences = {}
    with align_path.open("r") as f:
        current_name = None
        current_seq = ""
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if current_name:
                    sequences[current_name] = current_seq
                current_name = line[1:].split()[0]
                current_seq = ""
            else:
                current_seq += line
        if current_name:
            sequences[current_name] = current_seq

    if not sequences:
        return stats

    stats["num_sequences"] = len(sequences)
    alignment_length = len(next(iter(sequences.values())))
    stats["alignment_length"] = alignment_length

    # Count gaps and calculate other statistics
    gap_count = 0
    conserved = 0
    variable = 0
    parsimony = 0

    for pos in range(alignment_length):
        # Get characters at this position
        chars = []
        for seq_name, seq in sequences.items():
            if pos < len(seq):
                char = seq[pos].upper()
                if char != "-":
                    chars.append(char)
                else:
                    gap_count += 1

        # Check if position is conserved or variable
        if not chars:
            continue

        unique_chars = set(chars)

        if len(unique_chars) == 1:
            conserved += 1
        else:
            variable += 1
            # Check if parsimony informative (at least 2 different chars, each appearing 2+ times)
            char_counts = {}
            for char in chars:
                char_counts[char] = char_counts.get(char, 0) + 1
            multi_count = sum(1 for count in char_counts.values() if count >= 2)
            if multi_count >= 2:
                parsimony += 1

    total_positions = stats["num_sequences"] * alignment_length
    if total_positions > 0:
        stats["gap_percentage"] = (gap_count / total_positions) * 100
        stats["gap_count"] = gap_count

    stats["conserved_sites"] = conserved
    stats["variable_sites"] = variable
    stats["parsimony_sites"] = parsimony

    # Calculate average pairwise identity
    identity_sum = 0.0
    comparison_count = 0
    seq_list = list(sequences.values())
    for i in range(len(seq_list)):
        for j in range(i + 1, len(seq_list)):
            matches = sum(1 for a, b in zip(seq_list[i], seq_list[j]) if a == b and a != "-")
            total = sum(1 for a, b in zip(seq_list[i], seq_list[j]) if a != "-" or b != "-")
            if total > 0:
                identity_sum += (matches / total) * 100
                comparison_count += 1

    if comparison_count > 0:
        stats["average_identity"] = identity_sum / comparison_count

    return stats


def get_run_name() -> str:
    """Extract run name from current working directory (e.g., hev_c1_run_001)."""
    cwd = pathlib.Path.cwd()
    # Look for run directory in path (format: *_run_*)
    for part in cwd.parts:
        if "_run_" in part:
            return part
    # Fallback to last directory component
    return cwd.name


def write_alignment_table(alignment_fasta: str, output_path: str) -> None:
    """Generate alignment statistics summary table."""
    stats = analyze_alignment_fasta(alignment_fasta)
    run_name = get_run_name()

    # Format gap percentage consistently
    gap_pct = f"{stats['gap_percentage']:.2f}" if isinstance(stats['gap_percentage'], float) else stats['gap_percentage']

    rows = [
        ["Run Name", "Tool", "Number of Seq", "Alignment Length", "Gap %", "Conserved", "Variable", "Parsimony Sites", "Avg Identity %", "Algorithm"],
        [
            run_name,
            "MAFFT",
            str(stats["num_sequences"]),
            str(stats["alignment_length"]),
            gap_pct,
            str(stats["conserved_sites"]),
            str(stats["variable_sites"]),
            str(stats["parsimony_sites"]),
            f"{stats['average_identity']:.1f}",
            "L-INS-i",
        ],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def write_trimming_table(alignment_fasta: str, trimmed_fasta: str, output_path: str) -> None:
    """Generate trimming statistics summary table using alignment length (width)."""
    align_path = pathlib.Path(alignment_fasta)
    trimmed_path = pathlib.Path(trimmed_fasta)
    run_name = get_run_name()

    # Read sequences from aligned FASTA (handles wrapped lines)
    aligned_seqs = []
    try:
        with align_path.open("r") as f:
            current_seq = []
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_seq:
                        aligned_seqs.append("".join(current_seq))
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_seq:
                aligned_seqs.append("".join(current_seq))
    except Exception:
        pass

    # Read sequences from trimmed FASTA (handles wrapped lines)
    trimmed_seqs = []
    try:
        with trimmed_path.open("r") as f:
            current_seq = []
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_seq:
                        trimmed_seqs.append("".join(current_seq))
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_seq:
                trimmed_seqs.append("".join(current_seq))
    except Exception:
        pass

    # Get alignment lengths (width, not total bases)
    align_length = len(aligned_seqs[0]) if aligned_seqs else 0
    trimmed_length = len(trimmed_seqs[0]) if trimmed_seqs else 0
    num_seqs = len(aligned_seqs)

    if align_length > 0:
        retained_pct = (trimmed_length / align_length) * 100
        removed_pct = 100 - retained_pct
        removed = align_length - trimmed_length
    else:
        retained_pct = 0
        removed_pct = 0
        removed = 0

    rows = [
        ["Run Name", "Tool", "Original Length", "Trimmed Length", "Removed", "Retained %", "Removed %", "Sequences", "Method"],
        [
            run_name,
            "trimAl",
            str(align_length),
            str(trimmed_length),
            str(removed),
            f"{retained_pct:.1f}",
            f"{removed_pct:.1f}",
            str(num_seqs),
            "automated1",
        ],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def extract_iqtree_model_selection(iqtree_path: str) -> list[list[str]]:
    """Extract model selection table from IQ-TREE output file."""
    rows = []
    if not pathlib.Path(iqtree_path).exists():
        return rows

    with open(iqtree_path) as f:
        content = f.read()

    # Extract the model selection table
    table_start = content.find("List of models sorted by BIC scores:")
    if table_start == -1:
        return rows

    table_section = content[table_start:table_start+2000]
    table_lines = table_section.split("\n")[2:15]  # Skip header lines and get table rows

    for line in table_lines:
        if line.strip() and not line.startswith("---") and not line.startswith("Model"):
            parts = line.split()
            if len(parts) >= 3:
                rows.append(parts[:3])  # Model, LogL, BIC

    return rows


def write_tree_table(iqtree_path: str, output_path: str) -> None:
    """Generate tree inference model selection table."""
    model_rows = extract_iqtree_model_selection(iqtree_path)

    if model_rows:
        header = ["Tool", "Model", "Log-Likelihood", "BIC"]
        rows = [["IQ-TREE v2.2+ (MFP)"] + row for row in model_rows]
    else:
        header = ["Tool", "Model", "Log-Likelihood", "BIC"]
        rows = [["IQ-TREE v2.2+ (MFP)", "N/A", "N/A", "N/A"]]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def extract_taxa_from_nex(nex_path: str) -> list[str]:
    """Extract taxa labels from Nexus file."""
    taxa = []
    if not pathlib.Path(nex_path).exists():
        return taxa

    with open(nex_path) as f:
        content = f.read()

    # Find TAXLABELS section
    start = content.find("TAXLABELS")
    end = content.find(";", start)
    if start != -1 and end != -1:
        taxlabels_section = content[start:end]
        lines = taxlabels_section.split("\n")[1:]
        for line in lines:
            line = line.strip()
            if line and not line.startswith("["):
                # Extract taxon name from [number] 'name' format
                match = re.search(r"'([^']+)'", line)
                if match:
                    taxa.append(match.group(1))
    return taxa


def extract_tree_metrics(iqtree_path: str) -> dict[str, str]:
    """Extract tree quality metrics and information from IQ-TREE."""
    metrics = {}
    if not pathlib.Path(iqtree_path).exists():
        return metrics

    with open(iqtree_path) as f:
        content = f.read()

    # Extract bootstrap replicates
    bs_match = re.search(r"(\d+) bootstrap", content)
    if bs_match:
        metrics["bootstrap_replicates"] = bs_match.group(1)

    # Extract tree type
    if "UNROOTED" in content:
        metrics["tree_type"] = "Unrooted"
    else:
        metrics["tree_type"] = "Rooted"

    # Count warnings
    near_zero = len(re.findall(r"near-zero internal branches", content))
    long_branches = len(re.findall(r"too long branches", content))
    metrics["near_zero_branches"] = str(near_zero)
    metrics["long_branches"] = str(long_branches)

    # Extract best model
    model_match = re.search(r"Best-fit model according to BIC: (\S+)", content)
    if model_match:
        metrics["best_model"] = model_match.group(1)

    # Extract sequence info
    seq_match = re.search(r"Input data: (\d+) sequences", content)
    if seq_match:
        metrics["num_sequences"] = seq_match.group(1)

    sites_match = re.search(r"with (\d+) columns", content)
    if sites_match:
        metrics["num_sites"] = sites_match.group(1)

    # Extract tree length
    tree_length_match = re.search(r"Total tree length \(sum of branch lengths\): ([\d.]+)", content)
    if tree_length_match:
        metrics["tree_length"] = tree_length_match.group(1)

    # Extract log-likelihood
    loglik_match = re.search(r"Log-likelihood of the tree: ([-\d.]+)", content)
    if loglik_match:
        metrics["log_likelihood"] = loglik_match.group(1)

    return metrics


def write_tree_taxa_table(nex_path: str, output_path: str) -> None:
    """Generate table with all taxa included in tree."""
    taxa = extract_taxa_from_nex(nex_path)

    if taxa:
        header = ["Sequence #", "Sequence ID", "Type"]
        rows = []
        for i, taxon in enumerate(taxa, 1):
            seq_type = "Sample (Consensus)" if "megahit" in taxon or "draft" in taxon else "Reference"
            rows.append([str(i), taxon, seq_type])
    else:
        header = ["Sequence #", "Sequence ID", "Type"]
        rows = []

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def write_tree_quality_table(iqtree_path: str, output_path: str) -> None:
    """Generate tree quality metrics table."""
    metrics = extract_tree_metrics(iqtree_path)

    rows = [
        ["Metric", "Value"],
        ["Tool", "IQ-TREE v2.2+"],
        ["Best-fit Model", metrics.get("best_model", "N/A")],
        ["Number of Sequences", metrics.get("num_sequences", "N/A")],
        ["Alignment Length (columns)", metrics.get("num_sites", "N/A")],
        ["Tree Type", metrics.get("tree_type", "N/A")],
        ["Bootstrap Replicates", metrics.get("bootstrap_replicates", "N/A")],
        ["Near-zero Internal Branches", metrics.get("near_zero_branches", "0")],
        ["Long Branches (>9.8)", metrics.get("long_branches", "0")],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def analyze_fasta_alignment(fasta_path: str) -> dict:
    """Analyze alignment statistics (gap %, variable sites, etc.)."""
    stats = {
        "gap_fraction": 0.0,
        "variable_sites": 0,
        "parsimony_informative": 0,
        "constant_sites": 0,
    }

    try:
        sequences = []
        current_seq = []
        with open(fasta_path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_seq:
                        sequences.append("".join(current_seq))
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_seq:
                sequences.append("".join(current_seq))

        if not sequences:
            return stats

        length = len(sequences[0])
        total_cells = len(sequences) * length
        gap_count = sum(seq.count("-") for seq in sequences)
        stats["gap_fraction"] = (gap_count / total_cells * 100) if total_cells else 0.0

        for idx in range(length):
            bases = []
            for seq in sequences:
                base = seq[idx].upper()
                if base not in {"-", "N", "?"}:
                    bases.append(base)

            if not bases:
                continue

            unique_bases = len(set(bases))
            if unique_bases == 1:
                stats["constant_sites"] += 1
            else:
                stats["variable_sites"] += 1
                base_counts = {}
                for base in bases:
                    base_counts[base] = base_counts.get(base, 0) + 1
                if sum(1 for count in base_counts.values() if count >= 2) >= 2:
                    stats["parsimony_informative"] += 1

    except Exception:
        pass

    return stats


def load_sample_ids_from_tsv(tsv_path: str) -> set:
    """Load sample IDs from consensus selection file."""
    samples = set()
    try:
        with open(tsv_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                if row.get("Pass Filter") == "Yes":
                    samples.add(row.get("Sample ID", "").strip())
    except Exception:
        pass
    return samples


def count_references_by_genotype(metadata_path: str) -> dict:
    """Count reference sequences by genotype from metadata file."""
    genotype_counts = {}

    print(f"DEBUG: count_references_by_genotype called with: {metadata_path}", file=sys.stderr)
    print(f"DEBUG: CWD: {pathlib.Path.cwd()}", file=sys.stderr)
    print(f"DEBUG: Files in CWD: {list(pathlib.Path.cwd().glob('*'))}", file=sys.stderr)
    print(f"DEBUG: Files in parent: {list(pathlib.Path.cwd().parent.glob('*'))}", file=sys.stderr)
    logger.info(f"count_references_by_genotype called with: {metadata_path}")

    # Try multiple possible paths
    possible_paths = [
        metadata_path,
        pathlib.Path(metadata_path).name,  # Just filename if full path was given
        str(pathlib.Path.cwd() / pathlib.Path(metadata_path).name),  # In current directory
    ]

    # Search for the file in parent directories if original path fails
    if not pathlib.Path(metadata_path).exists():
        # Try searching for tree_ref_accessions.tsv in parent directories
        search_name = "tree_ref_accessions.tsv"
        for parent in [pathlib.Path.cwd()] + list(pathlib.Path.cwd().parents)[:5]:
            candidate = parent / search_name
            if candidate.exists():
                possible_paths.append(str(candidate))
                logger.info(f"Found candidate at: {candidate}")
                print(f"DEBUG: Found candidate at: {candidate}", file=sys.stderr)

    try:
        metadata_file = None
        for path in possible_paths:
            print(f"DEBUG: Trying path: {path}", file=sys.stderr)
            logger.info(f"Trying path: {path}")
            if pathlib.Path(path).exists():
                metadata_file = path
                print(f"DEBUG: Found metadata file at: {metadata_file}", file=sys.stderr)
                logger.info(f"Found metadata file at: {metadata_file}")
                break

        if not metadata_file:
            print(f"DEBUG: Metadata file not found. Tried: {possible_paths}", file=sys.stderr)
            logger.warning(f"Metadata file not found. Tried: {possible_paths}")
            return genotype_counts

        with open(metadata_file) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                genotype = row.get("genotype", "").strip()
                if genotype:
                    genotype_counts[genotype] = genotype_counts.get(genotype, 0) + 1
        print(f"DEBUG: Successfully counted references: {genotype_counts}", file=sys.stderr)
        logger.info(f"Successfully counted references from {metadata_file}: {genotype_counts}")
    except Exception as e:
        print(f"DEBUG: Exception: {e}", file=sys.stderr)
        logger.warning(f"Could not read metadata file {metadata_path}: {e}", exc_info=True)
    return genotype_counts


def count_tree_tips(treefile_path: str) -> int:
    """Count number of terminal nodes (tips) in phylogenetic tree."""
    if not treefile_path or not pathlib.Path(treefile_path).exists():
        return 0
    try:
        from Bio import Phylo
        tree = Phylo.read(treefile_path, "newick")
        return len(tree.get_terminals())
    except Exception:
        return 0


def write_tree_summary_table(
    iqtree_path: str,
    filtering_tsv: str,
    aligned_fasta: str,
    trimmed_fasta: str,
    treefile_path: str,
    metadata_tsv: str,
    output_path: str
) -> None:
    """Generate tree summary table matching HPV format for HEV genotypes."""
    # Get alignment statistics by reading complete sequences (handles wrapped lines)
    aligned_seqs = []
    try:
        with open(aligned_fasta) as f:
            current_seq = []
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_seq:
                        aligned_seqs.append("".join(current_seq))
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_seq:
                aligned_seqs.append("".join(current_seq))
    except Exception:
        pass

    trimmed_seqs = []
    try:
        with open(trimmed_fasta) as f:
            current_seq = []
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_seq:
                        trimmed_seqs.append("".join(current_seq))
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_seq:
                trimmed_seqs.append("".join(current_seq))
    except Exception:
        pass

    # Get alignment lengths (width) and sequence counts
    aligned_len = len(aligned_seqs[0]) if aligned_seqs else 0
    trimmed_len = len(trimmed_seqs[0]) if trimmed_seqs else 0
    actual_num_seqs = len(aligned_seqs)  # Count actual sequences in alignment

    # Calculate alignment statistics
    aligned_stats = analyze_fasta_alignment(aligned_fasta)
    trimmed_stats = analyze_fasta_alignment(trimmed_fasta)

    # Get sequence counts - dynamically from metadata
    sample_ids = load_sample_ids_from_tsv(filtering_tsv)
    sample_count = len(sample_ids)

    # Count reference sequences by genotype from metadata file (not hardcoded)
    logger.info(f"write_tree_summary_table: calling count_references_by_genotype with metadata_tsv={metadata_tsv}")
    genotype_counts = count_references_by_genotype(metadata_tsv)
    logger.info(f"write_tree_summary_table: genotype_counts returned={genotype_counts}")
    ref_c1 = genotype_counts.get("HEV-C1", 0)
    ref_c2 = genotype_counts.get("HEV-C2", 0)
    ref_c3 = genotype_counts.get("HEV-C3", 0)
    ref_c4 = genotype_counts.get("HEV-C4", 0)  # C4 is outgroup
    total_refs = ref_c1 + ref_c2 + ref_c3 + ref_c4
    logger.info(f"write_tree_summary_table: refs c1={ref_c1}, c2={ref_c2}, c3={ref_c3}, c4={ref_c4}, total={total_refs}")
    # Use actual sequence count from alignment file for consistency
    total_seqs = actual_num_seqs if actual_num_seqs > 0 else (sample_count + total_refs)

    # Calculate trimmed retained percentage
    retained_pct = ""
    if aligned_len > 0:
        retained_pct = f"{(trimmed_len / aligned_len * 100):.1f}"

    # Extract IQ-TREE metrics
    metrics = extract_tree_metrics(iqtree_path)
    tree_tips = count_tree_tips(treefile_path) if treefile_path else ""

    rows = [
        ["Metric", "Value"],
        ["Sample sequences", str(sample_count)],
        ["Reference sequences (C1)", str(ref_c1)],
        ["Reference sequences (C2)", str(ref_c2)],
        ["Reference sequences (C3)", str(ref_c3)],
        ["Reference sequences (C4 - Outgroup)", str(ref_c4)],
        ["Total sequences", str(total_seqs)],
        ["Aligned length (bp)", str(aligned_len)],
        ["Trimmed length (bp)", str(trimmed_len)],
        ["Trimmed retained (%)", retained_pct],
        ["Aligned gap fraction", f"{aligned_stats['gap_fraction']:.2f}"],
        ["Trimmed gap fraction", f"{trimmed_stats['gap_fraction']:.2f}"],
        ["Trimmed variable sites", str(trimmed_stats['variable_sites'])],
        ["Trimmed parsimony-informative sites", str(trimmed_stats['parsimony_informative'])],
        ["Trimmed constant sites", str(trimmed_stats['constant_sites'])],
        ["Tree tips", str(tree_tips)],
        ["IQ-TREE best-fit model", metrics.get("best_model", "N/A")],
        ["IQ-TREE log-likelihood", metrics.get("log_likelihood", "N/A")],
        ["IQ-TREE tree length", metrics.get("tree_length", "N/A")],
    ]

    with pathlib.Path(output_path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerows(rows)


def main(
    methods_md: str,
    diagram_svg: str,
    report_path: str,
    env_yml: str,
    filtering_tsv: str,
    alignment_fasta: str,
    trimmed_fasta: str,
    tree_iqtree: str,
    tree_splits_nex: str,
    tree_treefile: str,
    tree_ref_metadata: str,
    methods_html: str,
    diagram_html: str,
    locations_tsv: str = None,
    software_versions_tsv: str = None,
    filtering_table: str = None,
    alignment_table: str = None,
    trimming_table: str = None,
    tree_table: str = None,
    tree_taxa_table: str = None,
    tree_quality_table: str = None,
    tree_summary_table: str = None,
) -> int:
    """Generate all MultiQC input files."""
    print(f"DEBUG: main() called with tree_ref_metadata={tree_ref_metadata}", file=sys.stderr)
    write_methods_html(methods_md, methods_html)
    write_pipeline_diagram_html(filtering_tsv, tree_ref_metadata, diagram_html)
    if locations_tsv:
        write_locations_tsv(locations_tsv, report_path)
    if software_versions_tsv:
        write_software_versions_tsv(software_versions_tsv, env_yml)
    if filtering_table:
        write_filtering_table(filtering_tsv, filtering_table)
    if alignment_table:
        write_alignment_table(alignment_fasta, alignment_table)
    if trimming_table:
        write_trimming_table(alignment_fasta, trimmed_fasta, trimming_table)
    if tree_table:
        write_tree_table(tree_iqtree, tree_table)
    if tree_taxa_table:
        write_tree_taxa_table(tree_splits_nex, tree_taxa_table)
    if tree_quality_table:
        write_tree_quality_table(tree_iqtree, tree_quality_table)
    if tree_summary_table:
        write_tree_summary_table(tree_iqtree, filtering_tsv, alignment_fasta, trimmed_fasta, tree_treefile, tree_ref_metadata, tree_summary_table)
    return 0


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    set_logger(verbose, quiet)

    methods_md = str(arguments["<methods_md>"])
    diagram_svg = str(arguments["<diagram_svg>"])
    report_path = str(arguments["<report_path>"])
    env_yml = str(arguments["<env_yml>"])
    filtering_tsv = str(arguments["<filtering_tsv>"])
    alignment_fasta = str(arguments["<alignment_fasta>"])
    trimmed_fasta = str(arguments["<trimmed_fasta>"])
    tree_iqtree = str(arguments["<tree_iqtree>"])
    tree_splits_nex = str(arguments["<tree_splits_nex>"])
    tree_treefile = str(arguments["<tree_treefile>"])
    tree_ref_metadata = str(arguments["<tree_ref_metadata>"])
    methods_html = require_option(arguments["--methods-html"], "--methods-html")
    diagram_html = require_option(arguments["--diagram-html"], "--diagram-html")
    locations_tsv = arguments.get("--locations-tsv")
    software_versions_tsv = require_option(arguments["--software-versions-tsv"], "--software-versions-tsv")
    filtering_table = require_option(arguments["--filtering-table"], "--filtering-table")
    alignment_table = require_option(arguments["--alignment-table"], "--alignment-table")
    trimming_table = require_option(arguments["--trimming-table"], "--trimming-table")
    tree_table = arguments.get("--tree-table")
    tree_taxa_table = arguments.get("--tree-taxa-table")
    tree_quality_table = arguments.get("--tree-quality-table")
    tree_summary_table = require_option(arguments["--tree-summary-table"], "--tree-summary-table")

    sys.exit(
        main(
            methods_md=methods_md,
            diagram_svg=diagram_svg,
            report_path=report_path,
            env_yml=env_yml,
            filtering_tsv=filtering_tsv,
            alignment_fasta=alignment_fasta,
            trimmed_fasta=trimmed_fasta,
            tree_iqtree=tree_iqtree,
            tree_splits_nex=tree_splits_nex,
            tree_treefile=tree_treefile,
            tree_ref_metadata=tree_ref_metadata,
            methods_html=methods_html,
            diagram_html=diagram_html,
            locations_tsv=locations_tsv,
            software_versions_tsv=software_versions_tsv,
            filtering_table=filtering_table,
            alignment_table=alignment_table,
            trimming_table=trimming_table,
            tree_table=tree_table,
            tree_taxa_table=tree_taxa_table,
            tree_quality_table=tree_quality_table,
            tree_summary_table=tree_summary_table,
        )
    )
