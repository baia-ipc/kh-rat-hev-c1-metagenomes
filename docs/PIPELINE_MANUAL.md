# Pipeline Manual

> This manual documents the pipeline's workspace model, wrappers, parameters, and
> outputs in full. To **reproduce the published `analysis-2026` results**, follow
> the focused guides instead: [REPRODUCE_FROM_SRA.md](REPRODUCE_FROM_SRA.md) (full
> pipeline from SRA) or [REPRODUCE_FROM_GENBANK.md](REPRODUCE_FROM_GENBANK.md)
> (phylogeny from the GenBank assemblies).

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

New runs also use a shared Conda cache under:

- `workspace/shared/conda/envs/` for built environments
- `workspace/shared/conda/pkgs/` for the package cache

Existing historical runs are left unchanged and may still use older run-local Conda cache locations.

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
- uses the legacy run-local `conda_pkgs/` cache if that directory exists for the selected run
- otherwise uses the shared Conda package cache under `workspace/shared/conda/pkgs/`

After the genome tree, the main pipeline also computes pairwise identity among
the HEV-C1 genomes (`outs/7_phylogenetic_analysis/6_pairwise_identity/`) and
builds per-gene trees for ORF1, ORF2 and ORF3 (`outs/9_genes_tree/`). The gene
trees download the references' GenBank records from NCBI. Set
`params.pairwise_identity_in_main = false` or `params.genes_tree_in_main = false`
in the run's `user.config` to skip either.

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

Reads-first taxonomy selection and assembly:

```bash
code/bin/run_reads_taxonomy_selection_and_assembly.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Assembly-first with contig taxonomy selection:

```bash
code/bin/run_assembly_and_contigs_taxonomy_selection.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Compatibility wrapper for the historical taxonomy command:

```bash
code/bin/run_taxonomy_assembly.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Tree reference preparation:

```bash
code/bin/run_tree_refdata_prep.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Polishing and annotation:

```bash
code/bin/run_polishing_and_annotation.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Phylogenetic analysis:

```bash
code/bin/run_phylogenetic_analysis.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Pairwise identity (needs the phylogenetic analysis outputs):

```bash
code/bin/run_pairwise_identity.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Gene trees (needs the polishing-and-annotation and phylogenetic analysis outputs):

```bash
code/bin/run_genes_tree.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Variant analysis (needs the polishing-and-annotation outputs):

```bash
code/bin/run_variant_analysis.sh --workspace workspace --run-id <run_id> -- -with-conda
```

Standalone analyses and the main pipeline share the same run-local output
contract.

## Taxonomy-recovery parameters

The read-classifier-backed `4a` workflow uses these run-local user parameters:

- `taxonomy_assembly_classifier`
- `taxonomy_assembly_kraken_db`
- `taxonomy_assembly_centrifuge_db`
- `taxonomy_assembly_read_selection_taxid`
- `taxonomy_assembly_run_megahit`
- `taxonomy_assembly_run_metaspades`
- `taxonomy_assembly_consensus_min_depth`

`taxonomy_assembly_classifier` accepts `kraken2`, `centrifuge`, or `none`.
`kraken2` and `centrifuge` require a valid database in the matching `*_db`
parameter; `none` runs no classifier and needs no database. The default is
`none`. The `taxonomy_assembly_read_selection_taxid` targets `Hepeviridae`
(`NCBI:txid3079366`) so the read-classifier `4a` branch extracts HEV-family reads
instead of all viral reads. Because the `4a` branch selects reads by classifier
taxon, it requires `kraken2` or `centrifuge` (not `none`).

The assembly-first `4b` workflow reuses the same assembler and consensus
parameters, but it does not run a read-classifier stage before assembly. It
screens assembled contigs against rat, human, and HEV references with `minimap2`
and BLASTn — which is what selects the HEV contigs and builds the draft reference.
The classifier (`kraken2`/`centrifuge`) is used in `4b` only to label the
remaining non-host, non-HEV contigs for the residual-taxonomy QC breakdown; with
`taxonomy_assembly_classifier = 'none'` that breakdown is omitted and **no
taxonomy database is required**, while the recovered genomes, annotations, and
tree are unchanged.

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

Each run keeps its own outputs separate from all other runs. Published workflow outputs use short lexical prefixes so lexical listings match pipeline order. The current stage labels are `1_refdata_prep`, `2_input_qc`, `3_host_depletion`, `4a_reads_taxonomy_selection_and_assembly` or `4b_assembly_and_contigs_taxonomy_selection`, `5_tree_refdata_prep`, `6_polishing_and_annotation`, `7_phylogenetic_analysis`, `8_variant_analysis`, and `9_genes_tree`. Pairwise identity is published inside the phylogenetic analysis stage, as `7_phylogenetic_analysis/6_pairwise_identity`.

Use `1_`, `2_`, `3_` style prefixes while the pipeline has fewer than ten stages. If a tenth stage is added, renumber the full published series to `01_`, `02_`, ... `10_` so lexical ordering remains correct. Alternative implementations within a stage family should use letter suffixes such as `4a_reads_taxonomy_selection_and_assembly` and `4b_assembly_and_contigs_taxonomy_selection`.

Main output locations are:

- `workspace/runs/<run_id>/outs/<stage_label>/`, one folder per stage, using the labels above
- `workspace/runs/<run_id>/results/`, curated deliverables:
  - `results/assembly/`: corrected consensus genomes
  - `results/annotation/`: genome annotations (GFF)
  - `results/taxonomy/`: per-sample coverage tables
  - `results/phylogenetics/`: genome tree files and images
  - `results/pairwise_identity/`: ranked pairwise identity table and summary
  - `results/submission/`: GenBank (`genbank/`) and SRA (`sra/`) submission files
- `workspace/runs/<run_id>/reports/`
- `workspace/runs/<run_id>/work/`
- `workspace/runs/<run_id>/logs/nextflow.log`

Shared reusable assets are outside the run:

- unchanged references:
  `workspace/shared/refdata_sets/<refdata_set_id>/refdata/`
- reusable host-depletion indexes and other derived assets:
  `workspace/shared/derived_sets/<derived_set_id>/derived_data/`

## Current reports

Current MultiQC report deliverables are:

- `workspace/runs/<run_id>/reports/1_refdata_prep.multiqc.html`
- `workspace/runs/<run_id>/reports/2_input_qc.multiqc.html`
- `workspace/runs/<run_id>/reports/3_host_depletion.multiqc.html`
- `workspace/runs/<run_id>/reports/4a_reads_taxonomy_selection_and_assembly.multiqc.html`
- `workspace/runs/<run_id>/reports/4b_assembly_and_contigs_taxonomy_selection.multiqc.html`
- `workspace/runs/<run_id>/reports/5_tree_refdata_prep.multiqc.html`
- `workspace/runs/<run_id>/reports/6_polishing_and_annotation.multiqc.html`
- `workspace/runs/<run_id>/reports/7_phylogenetic_analysis.multiqc.html`
- `workspace/runs/<run_id>/reports/8_variant_analysis.multiqc.html`
