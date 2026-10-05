# Reproduce the phylogenetic analysis from the sequences published in GenBank

This document describes how to start from the published genome assemblies
(GenBank `PZ527877`–`PZ527889`) and run the phylogenetic analysis.

It covers **13 genomes**, one per deposited assembly. Of the 14 sequenced
samples, HAR0472 did not yield a final assembly and so has no GenBank record.

The run created by this document will be named **`phylogenetic-analysis-2026`**.

---

## Setup

### Project directory

The analysis will be performed in a directory that you wish.
These instructions assume that the directory is initially empty
and is called here `$PROJECT_ROOT`.

All the commands below are run from the project root.

### Pipeline code

Place the pipeline code at `$PROJECT_ROOT/code`, e.g. by cloning
it from Github (``git clone https://github.com/baia-ipc/kh-rat-hev-c1-metagenomes/).

### Prerequisites: Nextflow, Java, Conda/Mamba, Python

Make sure the following software is available and in your `PATH`:

| Tool | Version | Purpose |
|------|-----------------------------------|---------|
| Nextflow | **25.04.3** | workflow engine, the version indicated was used for development |
| Java (JRE/JDK) | 17+ (required by Nextflow) | runs Nextflow |
| Conda or Mamba | any recent | the pipeline builds one conda env per stage automatically (`-with-conda`) |
| Python | 3.8+ | the workspace-management helper scripts |

---

## Step 1: Prepare the run

This initializes the workspace, creates the `phylogenetic-analysis-2026` run, and
installs the presets (including the tree reference manifest this path needs). The
run is distinctly named but uses the shared `analysis-2026` preset data, so pass
both:

```bash
code/run_presets/prepare_run.sh workspace phylogenetic-analysis-2026 analysis-2026
```

You can ignore any full-pipeline next-step hints it prints — for this path only
the steps below apply.

---

## Step 2: Prepare the tree reference panel

The analysis aligns the sample genomes against the curated reference panel listed
in `tree_ref_accessions.tsv` (installed in Step 1). Prepare it once with the
tree-refdata wrapper:

```bash
code/bin/run_tree_refdata_prep.sh --workspace workspace --run-id phylogenetic-analysis-2026 -- -with-conda
```

This populates
`workspace/shared/refdata_sets/hev_c1_default_refs_v1/refdata/tree_reference/`.

---

## Step 3: Download the polished assemblies from GenBank

`prepare_run.sh` already staged two files in the run directory: the
sample-to-accession mapping `genbank_accessions.tsv` (the 13 samples mapped to
GenBank `PZ527877`–`PZ527889` in sample order) and the ready-to-use candidates
table `genbank_inputs/candidates.tsv`. Download the assemblies with the helper
script (it reads the staged mapping and writes one FASTA per sample into
`genbank_inputs/`):

```bash
code/run_presets/fetch_genbank_assemblies.sh workspace phylogenetic-analysis-2026
```

The staged `candidates.tsv` points the phylogenetics step at
`genbank_inputs/<sample>.fasta`, with passing sentinel depth and coverage values
(these are finished genomes, so depth/coverage are not meaningful). Quality
filtering keeps a genome only if its mean depth ≥ 50, reference coverage breadth
≥ 80 %, and N content ≤ 5 %; the sentinel values pass the first two, and the
finished genomes pass the N filter.

---

## Step 4: Run the phylogenetic analysis

Point the phylogenetics step at the staged candidates table with the
`--phylogenetic_analysis_candidates_tsv` Nextflow parameter (a path relative to the
run directory):

```bash
code/bin/run_phylogenetic_analysis.sh --workspace workspace --run-id phylogenetic-analysis-2026 \
    -- -with-conda --phylogenetic_analysis_candidates_tsv genbank_inputs/candidates.tsv
```

---

## Step 5: Where the results land

- `workspace/runs/phylogenetic-analysis-2026/results/phylogenetics/` — the tree and
  alignment deliverables.
- `workspace/runs/phylogenetic-analysis-2026/reports/7_phylogenetic_analysis.multiqc.html`
  — the report.
- `workspace/runs/phylogenetic-analysis-2026/outs/7_phylogenetic_analysis/` —
  per-step intermediates.

See [PIPELINE_MANUAL.md](PIPELINE_MANUAL.md) for the complete reference and
[methods/phylogenetic_analysis.md](methods/phylogenetic_analysis.md) for the
method.

---

## Troubleshooting

### Conda

The wrappers auto-detect your conda installation (via `conda info --base`, the
conda binary on your `PATH`, `CONDA_PREFIX`, and common install locations).
If auto-detection fails — e.g. conda lives in
a non-standard location that is not on your `PATH` — copy
`code/config/local.env.example` to `code/config/local.env` and set `CONDA_SH` to
your `etc/profile.d/conda.sh`:

```bash
cp code/config/local.env.example code/config/local.env
```

then edit code/config/local.env and set, e.g.:

```bash
# CONDA_SH="$HOME/miniconda3/etc/profile.d/conda.sh"
```

