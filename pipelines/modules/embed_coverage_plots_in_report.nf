/*
 * Embed consensus coverage plots gallery into the main MultiQC report.
 *
 * Method:
 * - takes the main MultiQC report (HTML) and coverage plots gallery
 * - extracts styling and content from gallery
 * - inserts as new section in main report
 * - outputs updated report with embedded plots
 *
 * Usage:
 *   Import `EMBED_COVERAGE_PLOTS_IN_REPORT` after coverage gallery and MultiQC
 *   report are both available.
 *
 */
process EMBED_COVERAGE_PLOTS_IN_REPORT {
    label 'taxonomy_assembly_light'
    publishDir "${launchDir}/${params.taxonomy_assembly_multiqc_outs_dir}", mode: 'copy', overwrite: true

    input:
    path(multiqc_report)
    path(coverage_gallery_html)

    output:
    path("4b_assembly_and_contigs_taxonomy_selection.multiqc.html"), emit: report_with_plots

    script:
    """
    python3 << 'EOF'
import re

# Read the original report
with open('${multiqc_report}', 'r') as f:
    html = f.read()

# Read the gallery HTML
with open('${coverage_gallery_html}', 'r') as f:
    gallery_html = f.read()

# Extract just the body content from gallery
body_match = re.search(r'<body[^>]*>(.*)</body>', gallery_html, re.DOTALL)
if not body_match:
    print("Error: Could not find body content in gallery HTML")
    exit(1)

gallery_body = body_match.group(1)

# Extract style and content
style_match = re.search(r'<style>(.*?)</style>', gallery_body, re.DOTALL)
style_content = style_match.group(1) if style_match else ""

content_match = re.search(r'<div class="container">(.*)</div>\\s*</div>', gallery_body, re.DOTALL)
if not content_match:
    print("Error: Could not find container in gallery HTML")
    exit(1)

coverage_content = content_match.group(1)

# Create HTML section matching MultiQC format
coverage_html_section = f'''
    <div id="mqc-module-section-consensus_coverage_plots-module" class="mqc-module-section">
        <div class="mqc-module-section-first">
            <div class="mqc-module-title-section">
                <h2>Consensus Coverage Plots</h2>
            </div>
            <div class="mqc-section mqc-section-consensus_coverage_plots-module">
                <style>
                {style_content}
                </style>
                <div class="coverage-gallery-container">
                    {coverage_content}
                </div>
            </div>
        </div>
    </div>
'''

# Find the last mqc-module-section and insert after it
last_module_end = html.rfind('</div> <!-- end mqc-module-section-first -->')
if last_module_end == -1:
    # Try alternative closing pattern
    matches = list(re.finditer(r'</div>\\s*</div>\\s*</div>\\s*<div id="mqc-module-section', html))
    if matches:
        last_module_end = matches[-1].start()
    else:
        print("Error: Could not find module section closing tags")
        exit(1)
else:
    # Move to after the closing comment
    last_module_end = html.find('-->', last_module_end) + 3

# Insert the coverage section
modified_html = html[:last_module_end] + '\\n' + coverage_html_section + html[last_module_end:]

# Write output
with open('4b_assembly_and_contigs_taxonomy_selection.multiqc.html', 'w') as f:
    f.write(modified_html)

print(f"✓ Coverage plots embedded into report")
print(f"  Original size: {len(html):,} bytes")
print(f"  New size: {len(modified_html):,} bytes")
EOF
    """
}
