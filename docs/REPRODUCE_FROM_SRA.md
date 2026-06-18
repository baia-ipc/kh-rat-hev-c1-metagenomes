# Reproduce the full analysis from the reads deposited in SRA

This document describes how to start from the raw sequencing reads (SRA BioProject
`PRJNA1478408`) and run the entire pipeline — QC, host depletion, assembly,
polishing and annotation, and the phylogenetic tree — regenerating the polished
genome assemblies and every downstream deliverable.

The run created by this document will be named **`analysis-2026`**.

---

## Setup

### Project directory

The analysis will be performed in a directory that you wish.
These instructions assume that the directory is initially empty
and is called here `$PROJECT_ROOT`.

All the commands below are run from the project root.

### Pipeline code

Place the pipeline code at `$PROJECT_ROOT/code`, e.g. by cloning
it from Github (``git clone https://github.com/ipc-baia/kh-rat-hev-c1-metagenomes/).

### Prerequisites: Nextflow, Java, Conda/Mamba, Python

Make sure the following software is available and in your `PATH`:

| Tool | Version | Purpose |
|------|-----------------------------------|---------|
| Nextflow | **25.04.3** | workflow engine, the version indicated was used for development |
| Java (JRE/JDK) | 17+ (required by Nextflow) | runs Nextflow |
| Conda or Mamba | any recent | the pipeline builds one conda env per stage automatically (`-with-conda`) |
| Python | 3.8+ | the workspace-management helper scripts |
| SRA Toolkit (`prefetch`, `fasterq-dump`) | any recent | downloading the raw reads |

The full pipeline also needs a
**Kraken2 standard database** (installed separately) and a machine with several CPU
cores and **≈100 GB RAM** for it.

---

## Step 1: Prepare the run

This initializes the workspace, creates the `analysis-2026` run, and installs the
preset manifests and configuration (including the sample manifest, the reference
manifests, and the per-sample SRA accession list):

```bash
code/run_presets/prepare_run.sh workspace analysis-2026
```

---

## Step 2: Point `user.config` at your Kraken2 database

The contig-taxonomy-selection stage uses a **Kraken2 standard database**, which is
not downloaded by the pipeline. Install one separately (e.g. `kraken2-build
--standard` or a prebuilt standard index), then edit the single placeholder line in
`workspace/runs/analysis-2026/config/user.config`:

```groovy
    taxonomy_assembly_kraken_db = '/path/to/your/kraken2/standard'   // <-- EDIT
```

Any standard Kraken2 database reproduces the taxonomy selection, though exact read
classifications can differ slightly between database builds.

---

## Step 3: Download the raw reads from SRA

`prepare_run.sh` staged the per-sample SRA run accessions in the run directory.
Download and stage the reads with the helper script — it reads that mapping and
writes the paired FASTQs into the input set under the names the pipeline expects:

```bash
code/run_presets/fetch_sra_reads.sh workspace analysis-2026
```

After this, the input set's `input_data/` contains the 28 paired FASTQs
(`HAR0012_1.fastq.gz`, `HAR0012_2.fastq.gz`, … `HAR0472_2.fastq.gz`).

---

## Step 4: Run the pipeline

```bash
code/bin/run_main_pipeline.sh --workspace workspace --run-id analysis-2026 -- -with-conda
```

The wrapper validates the workspace, launches Nextflow from
`workspace/runs/analysis-2026/`, keeps Nextflow state under `nxf_home/`, writes the
log to `logs/nextflow.log`, and uses the shared conda caches under
`workspace/shared/conda/`. The first run downloads references and builds all conda
environments, so it is slow; if interrupted, add `-resume`:

```bash
code/bin/run_main_pipeline.sh --workspace workspace --run-id analysis-2026 -- -with-conda -resume
```

---

## Step 5: Where the results land

All outputs are under `workspace/runs/analysis-2026/`:

- `reports/` — the MultiQC HTML reports, one per stage:
  - `1_refdata_prep.multiqc.html`
  - `2_input_qc.multiqc.html`
  - `3_host_depletion.multiqc.html`
  - `4b_assembly_and_contigs_taxonomy_selection.multiqc.html`
  - `5_tree_refdata_prep.multiqc.html`
  - `6_polishing_and_annotation.multiqc.html`
  - `7_phylogenetic_analysis.multiqc.html`
- `outs/` — per-stage intermediate and published outputs.
- `results/` — curated deliverables: `results/qc/`, `results/host_depletion/`,
  `results/assembly/`, `results/consensus/`, `results/annotation/`,
  `results/phylogenetics/`, `results/submission/`.
- `work/` — Nextflow working directory (safe to delete after a successful run).
- `logs/nextflow.log` — the run log.

Reusable assets shared across runs live outside the run directory:

- downloaded references: `workspace/shared/refdata_sets/hev_c1_default_refs_v1/refdata/`
- derived host-depletion indexes etc.: `workspace/shared/derived_sets/analysis-2026/derived_data/`

The key biological deliverables are the polished consensus genomes in
`results/assembly/` / `results/consensus/`, their annotations in
`results/annotation/`, and the maximum-likelihood tree in `results/phylogenetics/`.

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
