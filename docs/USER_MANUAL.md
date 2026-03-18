# User Manual

## Overview

The HEV-C1 project now uses a strict two-root layout:

- `code/` contains the tracked pipeline implementation
- `workspace/` contains active inputs, active manifests, shared references,
  shared derived assets, run-local configs, logs, caches, and outputs

Normal pipeline execution must write only into `workspace/`.

## Workspace layout

The expected runtime layout is:

```text
workspace/
  shared/
    input_sets/
      <input_set_id>/
        input_data/
        metadata/
          samples.tsv
    refdata_sets/
      <refdata_set_id>/
        refdata/
        metadata/
          reference_accessions.tsv
    derived_sets/
      <derived_set_id>/
        derived_data/
        provenance/
  runs/
    <run_id>/
      config/
        nextflow.config
        user.config
      logs/
        nextflow.log
      nxf_home/
      work/
      outs/
      results/
      run_manifest.json
```

## Initialize a workspace

Create the workspace root:

```bash
code/bin/init_workspace.sh workspace
```

Create an input set:

```bash
code/bin/init_input_set.sh workspace <input_set_id>
```

Create a refdata set:

```bash
code/bin/init_refdata_set.sh workspace <refdata_set_id>
```

Create a run:

```bash
code/bin/init_run.sh workspace <run_id> <input_set_id> <refdata_set_id> [derived_set_id]
```

If `derived_set_id` is omitted, the run ID is used as the derived-set ID.

## Active manifests

The active manifests are outside `code/`:

- samples manifest:
  `workspace/shared/input_sets/<input_set_id>/metadata/samples.tsv`
- reference manifest:
  `workspace/shared/refdata_sets/<refdata_set_id>/metadata/reference_accessions.tsv`

The templates shipped with the code live in:

- `code/metadata/templates/samples.tsv`
- `code/metadata/templates/reference_accessions.tsv`

## Input data contract

Each input set must contain paired-end FASTQs or symlinks to them under:

`workspace/shared/input_sets/<input_set_id>/input_data/`

Expected naming is:

- `<sample_id>_1.fastq.gz`
- `<sample_id>_2.fastq.gz`

The active `samples.tsv` must point to those files with paths that are
relative from the run root, for example:

`../../shared/input_sets/<input_set_id>/input_data/HAR0012_1.fastq.gz`

## Run-local configuration

Each run contains:

- `config/user.config` for user-editable parameters
- `config/nextflow.config` for generated workspace path wiring

`config/user.config` should only contain user-facing analysis parameters such
as thread counts, quality thresholds, and toggles. Runtime paths are managed in
the generated run-local `nextflow.config`.

## Validate a run

Before running an analysis, validate the workspace contract:

```bash
code/bin/check_workspace.sh --workspace workspace --run-id <run_id>
```

The wrappers run the same validation automatically.

## Run the main pipeline

```bash
code/bin/run_main_pipeline.sh --workspace workspace --run-id <run_id> -- -with-conda
```

The wrapper:

- validates the selected run
- launches Nextflow from `workspace/runs/<run_id>/`
- stores `.nextflow` state under `nxf_home/`
- stores the Nextflow log under `logs/nextflow.log`

## Run standalone analyses

Refdata preparation:

```bash
code/bin/run_refdata_prep.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Input QC:

```bash
code/bin/run_input_qc.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Host depletion:

```bash
code/bin/run_host_depletion.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Standalone analyses and the main pipeline share the same run-local output
contract.

## Refdata behavior

Before downstream analysis, the main pipeline checks whether all references
listed in the active `reference_accessions.tsv` are already present under the
selected shared `refdata/` directory.

If one or more references are missing:

- when `params.auto_prepare_refdata = true`, the main pipeline runs the
  refdata-preparation workflow automatically
- when `params.auto_prepare_refdata = false`, the main pipeline stops with a
  clear error

## Output locations

Each run keeps its own outputs separate from all other runs.

Main output locations are:

- `workspace/runs/<run_id>/outs/refdata_prep/`
- `workspace/runs/<run_id>/outs/input_qc/`
- `workspace/runs/<run_id>/outs/host_depletion/`
- `workspace/runs/<run_id>/results/reports/`
- `workspace/runs/<run_id>/work/`
- `workspace/runs/<run_id>/logs/nextflow.log`

Shared reusable assets are outside the run:

- unchanged references:
  `workspace/shared/refdata_sets/<refdata_set_id>/refdata/`
- reusable host-depletion indexes and other derived assets:
  `workspace/shared/derived_sets/<derived_set_id>/derived_data/`

## Current reports

Current MultiQC report deliverables are:

- `workspace/runs/<run_id>/results/reports/refdata_prep.multiqc.html`
- `workspace/runs/<run_id>/results/reports/input_qc.multiqc.html`
- `workspace/runs/<run_id>/results/reports/host_depletion.multiqc.html`
