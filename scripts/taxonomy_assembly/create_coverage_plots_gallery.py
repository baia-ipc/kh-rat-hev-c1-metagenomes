#!/usr/bin/env python3
"""
Create an HTML gallery of consensus coverage plots for MultiQC integration.

Input: List of coverage plot SVG files
Output: HTML file with embedded SVG coverage plots
"""

import argparse
import json
from pathlib import Path
from collections import defaultdict


def create_gallery_html(coverage_plots_dir: Path, output_html: Path) -> None:
    """Create HTML gallery of all coverage plots."""

    # Find all SVG and JSON files
    svg_files = sorted(coverage_plots_dir.glob("*.coverage.svg"))
    json_files = {
        p.stem.replace('.coverage_summary', ''): p
        for p in coverage_plots_dir.glob("*.coverage_summary.json")
    }

    # Group by sample
    samples = defaultdict(dict)
    for svg_file in svg_files:
        # Extract sample_id and assembler from filename
        # Format: SAMPLEID.ASSEMBLER.coverage.svg
        parts = svg_file.stem.split('.')
        sample_id = parts[0]
        assembler = '.'.join(parts[1:-1])  # Handle assembler names with dots

        key = sample_id
        samples[key]['svg'] = svg_file
        samples[key]['assembler'] = assembler

        # Load coverage summary JSON if available
        json_key = f"{sample_id}.{assembler}"
        if json_key in json_files:
            try:
                with open(json_files[json_key], 'r') as f:
                    samples[key]['summary'] = json.load(f)
            except Exception:
                pass

    # Generate HTML
    html_content = """<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <style>
        body {
            font-family: Arial, sans-serif;
            background-color: #f5f5f5;
            margin: 0;
            padding: 20px;
        }
        .container {
            max-width: 1400px;
            margin: 0 auto;
        }
        h1 {
            color: #333;
            text-align: center;
            border-bottom: 3px solid #4CAF50;
            padding-bottom: 10px;
        }
        .sample-section {
            background-color: white;
            margin: 20px 0;
            padding: 20px;
            border-radius: 8px;
            box-shadow: 0 2px 4px rgba(0,0,0,0.1);
            page-break-inside: avoid;
        }
        .sample-title {
            font-size: 18px;
            font-weight: bold;
            color: #2196F3;
            margin-bottom: 10px;
            border-left: 4px solid #2196F3;
            padding-left: 10px;
        }
        .sample-stats {
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 15px;
            margin-bottom: 20px;
            font-size: 14px;
        }
        .stat-box {
            background-color: #f9f9f9;
            padding: 10px;
            border-radius: 4px;
            border-left: 3px solid #4CAF50;
        }
        .stat-label {
            color: #666;
            font-weight: bold;
        }
        .stat-value {
            color: #333;
            font-size: 16px;
            margin-top: 5px;
        }
        .plot-container {
            overflow-x: auto;
            margin-top: 20px;
        }
        svg {
            max-width: 100%;
            height: auto;
            display: block;
            margin: 0 auto;
        }
        .no-plots {
            text-align: center;
            color: #999;
            padding: 40px;
            font-size: 16px;
        }
    </style>
</head>
<body>
    <div class="container">
        <h1>Consensus Coverage Plots</h1>
"""

    if not samples:
        html_content += """        <div class="no-plots">
            No coverage plots found.
        </div>
"""
    else:
        for sample_id in sorted(samples.keys()):
            sample_data = samples[sample_id]
            svg_path = sample_data['svg']
            assembler = sample_data['assembler']
            summary = sample_data.get('summary', {})

            # Read SVG content
            with open(svg_path, 'r') as f:
                svg_content = f.read()

            # Extract SVG from file (remove XML declaration if present)
            if svg_content.startswith('<?xml'):
                svg_content = svg_content[svg_content.index('<svg'):]

            html_content += f"""        <div class="sample-section">
            <div class="sample-title">
                {sample_id} ({assembler})
            </div>
"""

            # Add statistics if available
            if summary and summary.get('status') == 'ok':
                html_content += """            <div class="sample-stats">
"""
                if 'mean_depth' in summary:
                    html_content += f"""                <div class="stat-box">
                    <div class="stat-label">Mean Depth</div>
                    <div class="stat-value">{summary['mean_depth']:.2f}x</div>
                </div>
"""
                if 'max_depth' in summary:
                    html_content += f"""                <div class="stat-box">
                    <div class="stat-label">Max Depth</div>
                    <div class="stat-value">{summary['max_depth']:.2f}x</div>
                </div>
"""
                if 'coverage_pct' in summary:
                    html_content += f"""                <div class="stat-box">
                    <div class="stat-label">Coverage</div>
                    <div class="stat-value">{summary['coverage_pct']:.1f}%</div>
                </div>
"""
                if 'covered_bases' in summary and 'total_bases' in summary:
                    html_content += f"""                <div class="stat-box">
                    <div class="stat-label">Covered Bases</div>
                    <div class="stat-value">{summary['covered_bases']:,} / {summary['total_bases']:,}</div>
                </div>
"""
                html_content += """            </div>
"""

            # Add SVG plot
            html_content += f"""            <div class="plot-container">
                {svg_content}
            </div>
        </div>
"""

    html_content += """    </div>
</body>
</html>
"""

    # Write output
    with open(output_html, 'w') as f:
        f.write(html_content)

    print(f"Coverage plots gallery created: {output_html}")


def main():
    parser = argparse.ArgumentParser(
        description='Create HTML gallery of consensus coverage plots'
    )
    parser.add_argument(
        'plots_dir',
        type=Path,
        help='Directory containing coverage plot SVG and JSON files'
    )
    parser.add_argument(
        '--output',
        type=Path,
        required=True,
        help='Output HTML file path'
    )

    args = parser.parse_args()

    if not args.plots_dir.is_dir():
        print(f"Error: Directory not found: {args.plots_dir}")
        exit(1)

    create_gallery_html(args.plots_dir, args.output)


if __name__ == '__main__':
    main()
