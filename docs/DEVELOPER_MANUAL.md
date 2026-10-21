# Developer Manual

## Code and workspace split

The implementation repository is `code/`. Active runtime state lives in the
external `workspace/` root.

This split is mandatory:

- `code/` is for tracked implementation only
- `workspace/` is for inputs, shared references, shared derived assets,
  run-local config, Nextflow state, logs, operational outputs, and results

## Runtime path rules

The pipeline now follows these rules:

- code-owned assets such as scripts, diagrams, methods paragraphs, MultiQC
  configs, and Conda environment files are resolved from the code repository
- mutable runtime paths are resolved from the run root
- wrappers always launch Nextflow from `workspace/runs/<run_id>/`

In practice:

- `projectDir/..` is still used for code-owned assets under `code/`
- `launchDir` is used for outputs and active runtime paths

## Active manifests

The active manifests are no longer versioned under `code/metadata/`.

They live in:

- `workspace/shared/input_sets/<input_set_id>/metadata/samples.tsv`
- `workspace/shared/refdata_sets/<refdata_set_id>/metadata/reference_accessions.tsv`

`code/metadata/templates/` contains templates or examples only.

## Shared versus run-local state

Shared state:

- `shared/input_sets/`
- `shared/refdata_sets/`
- `shared/derived_sets/`

Run-local state:

- `runs/<run_id>/config/`
- `runs/<run_id>/logs/`
- `runs/<run_id>/nxf_home/`
- `runs/<run_id>/work/`
- `runs/<run_id>/outs/`
- `runs/<run_id>/results/`

Use `shared/derived_sets/` only for assets that are intentionally reusable
across runs. Parameter-sensitive exploratory outputs should remain inside a run.

## Generated run config

Each run receives a generated `config/nextflow.config` that:

- includes `code/nextflow.config`
- includes the run-local `user.config`
- sets `workDir = 'work'`
- wires the active manifest paths, refdata path, and derived-data path

Do not hand-wire runtime paths into the code repository.

## Wrapper contract

All supported wrappers require:

- `--workspace`
- `--run-id`

They:

- validate the workspace and run before launching
- set `NXF_HOME` to `runs/<run_id>/nxf_home`
- set `NXF_LOG` to `runs/<run_id>/logs/nextflow.log`
- execute Nextflow from the run directory

The old in-repo runtime layout is not supported anymore.

## Templates and scaffolding

Templates used by the workspace scaffold live in:

- `code/config/templates/`
- `code/metadata/templates/`

The workspace-management helper is:

- `code/scripts/workspace/manage_workspace.py`

The user-facing scaffold wrappers are:

- `code/bin/init_workspace.sh`
- `code/bin/init_input_set.sh`
- `code/bin/init_refdata_set.sh`
- `code/bin/init_run.sh`
- `code/bin/check_workspace.sh`

## Path enforcement

The validator checks:

- workspace tree presence
- run tree presence
- run manifest presence
- active manifest presence and minimal schema
- run-local config presence
- managed runtime path assignments in run-local `nextflow.config`
- that user-local config does not redefine path-managed parameters
- that run-local outputs and shared data do not resolve under `code/`

When adding new analyses, keep the same contract:

- user-facing path params belong in the generated run-local config, not in
  `code/config/templates/user.config`
- workflow outputs must resolve under the run root or a selected shared set,
  never under `code/`

## Taxonomy assembly

The `taxonomy_assembly` phase follows the same standalone-plus-shared-workflow
pattern as `input_qc` and `host_depletion`:

- standalone entrypoint in `code/pipelines/taxonomy_assembly.nf`
- reusable subworkflow in `code/pipelines/workflows/reads_taxonomy_selection_and_assembly_workflow.nf`
- thin per-step modules under `code/pipelines/modules/`

Classifier modularity is implemented at the workflow boundary:

- `Kraken2` and `Centrifuge` are supported through the same normalized
  extracted-read contract
- the assembly-first `4b` workflow additionally accepts `none`, which skips the
  classifier entirely (no database required); HEV-contig selection there is driven
  by BLASTn + minimap2, and the classifier only feeds the residual-taxonomy summary
- downstream assembly, remap, selection, and reporting logic must remain
  backend-agnostic
