#!/usr/bin/env bash
#
# Download the published GenBank assemblies for the phylogeny-only entry point.
#
# Reads the staged sample->accession mapping at
#   <workspace>/runs/<run_id>/genbank_accessions.tsv
# and writes one FASTA per sample to
#   <workspace>/runs/<run_id>/genbank_inputs/<sample>.fasta
#
# Usage:
#   code/run_presets/fetch_genbank_assemblies.sh <workspace_dir> [run_id]
#
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    printf 'Usage: %s <workspace_dir> [run_id]\n' "$(basename "$0")" >&2
    exit 1
fi

workspace_dir="$(cd "$1" && pwd -P)"
run_id="${2:-analysis-2026}"
run_dir="${workspace_dir}/runs/${run_id}"
mapping="${run_dir}/genbank_accessions.tsv"
out_dir="${run_dir}/genbank_inputs"

if [[ ! -f "${mapping}" ]]; then
    printf 'Mapping not found: %s\n' "${mapping}" >&2
    printf 'Run install_presets.sh / prepare_run.sh first.\n' >&2
    exit 1
fi

mkdir -p "${out_dir}"

while IFS=$'\t' read -r sample acc; do
    [[ -z "${sample}" || -z "${acc}" ]] && continue
    printf 'Downloading %s (%s)\n' "${sample}" "${acc}"
    curl -fsS \
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=fasta&retmode=text" \
        > "${out_dir}/${sample}.fasta"
done < "${mapping}"

printf 'Done. Assemblies written to %s\n' "${out_dir}"
