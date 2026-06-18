#!/usr/bin/env bash
#
# Download and stage the raw reads for the full-pipeline (SRA) entry point.
#
# Reads the staged sample->SRA-run mapping at
#   <workspace>/runs/<run_id>/sra_accessions.tsv
# and writes paired FASTQs to the input set as
#   <workspace>/shared/input_sets/hev_c1_current_inputs/input_data/<sample>_{1,2}.fastq.gz
#
# Requires the SRA Toolkit (prefetch, fasterq-dump) on PATH. Fill in the real run
# accessions in sra_accessions.tsv first (it ships with SRRXXXXXXX placeholders).
#
# Usage:
#   code/run_presets/fetch_sra_reads.sh <workspace_dir> [run_id]
#
set -euo pipefail

INPUT_SET_ID="hev_c1_current_inputs"

if [[ $# -lt 1 || $# -gt 2 ]]; then
    printf 'Usage: %s <workspace_dir> [run_id]\n' "$(basename "$0")" >&2
    exit 1
fi

workspace_dir="$(cd "$1" && pwd -P)"
run_id="${2:-analysis-2026}"
run_dir="${workspace_dir}/runs/${run_id}"
mapping="${run_dir}/sra_accessions.tsv"
input_data="${workspace_dir}/shared/input_sets/${INPUT_SET_ID}/input_data"
tmp_dir="${run_dir}/sra_tmp"

if [[ ! -f "${mapping}" ]]; then
    printf 'Mapping not found: %s\n' "${mapping}" >&2
    printf 'Run install_presets.sh / prepare_run.sh first.\n' >&2
    exit 1
fi

mkdir -p "${input_data}" "${tmp_dir}"

while IFS=$'\t' read -r sample srr; do
    [[ -z "${sample}" || -z "${srr}" ]] && continue
    if [[ "${srr}" == SRRXXXXXXX ]]; then
        printf 'Skipping %s: accession placeholder not filled in.\n' "${sample}" >&2
        continue
    fi
    printf 'Downloading %s (%s)\n' "${sample}" "${srr}"
    prefetch "${srr}" -O "${tmp_dir}"
    fasterq-dump "${tmp_dir}/${srr}" --split-files --outdir "${tmp_dir}"
    gzip -c "${tmp_dir}/${srr}_1.fastq" > "${input_data}/${sample}_1.fastq.gz"
    gzip -c "${tmp_dir}/${srr}_2.fastq" > "${input_data}/${sample}_2.fastq.gz"
done < "${mapping}"

printf 'Done. Reads staged in %s\n' "${input_data}"
