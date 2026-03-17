# User Manual

## Main pipeline

The main pipeline entrypoint is:

```bash
bin/run_main_pipeline.sh
```

### Refdata preparation

Before any downstream analysis is attempted, the main pipeline checks whether all reference assets listed in `metadata/reference_accessions.tsv` are already present under the configured `refdata_dir`.

If one or more references are missing:

- when `params.auto_prepare_refdata = true`, the main pipeline runs the refdata-preparation workflow automatically
- when `params.auto_prepare_refdata = false`, the main pipeline stops with a clear error and expects `params.refdata_dir` to point to a directory containing the reference-ID-based folders required by the manifest, for example `refdata/hev_c1_reference/`


## Refdata preparation

The repository provides a standalone reference-data preparation workflow:

```bash
bin/run_refdata_prep.sh
```

By default, the workflow reads the manifest in `metadata/reference_accessions.tsv`
and writes unchanged downloaded references into `refdata/`.
Validation and inventory outputs are written to `outs/refdata_prep/`.

The standalone refdata workflow uses the same repository-relative locations as
the main pipeline. Running it independently prepares the exact same `refdata/`
and `outs/refdata_prep/` content that the main pipeline expects.

The selected MultiQC report deliverable is:

- `results/reports/refdata_prep.multiqc.html`

## User-configurable parameters

User-editable runtime settings are defined in `config/user.config`.

The refdata-related switches are:

- `params.reference_manifest`: repository-relative path to the reference manifest
- `params.refdata_dir`: repository-relative directory where unchanged references are stored
- `params.auto_prepare_refdata`: enable or disable automatic refdata preparation from the main pipeline
- `params.force_refdata_download`: force redownload of references even if files already exist

`params.refdata_dir` defaults to `refdata`.

## Input QC workflow

The standalone input-QC workflow entrypoint is:

```bash
bin/run_input_qc.sh -with-conda
```

It validates paired inputs from `metadata/samples.tsv`, runs FastQC before and
after filtering, filters reads with fastp, and renders one MultiQC report with
per-sample before/after filtering metrics.

Main output locations:

- `outs/input_qc/trimmed/` for filtered FASTQs
- `outs/input_qc/fastqc/` for raw and filtered FastQC artifacts
- `outs/input_qc/metrics/` for validated manifests, fastp reports, and helper tables
- `outs/input_qc/multiqc/` for operational MultiQC files
- `results/reports/input_qc.multiqc.html` for the selected report deliverable
