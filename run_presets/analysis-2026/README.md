# `run_presets/analysis-2026/` — preset files for the reproduction runs

This directory holds the exact metadata and configuration files used by both
reproduction runs: the full pipeline (`analysis-2026`) and the phylogeny-only run
(`phylogenetic-analysis-2026`). In normal use you do **not** copy these by hand —
the one-command prep installs them for you (see below). The table at the end
documents where each file goes, for reference or manual setup.

The reproduction guides [docs/REPRODUCE_FROM_SRA.md](../../docs/REPRODUCE_FROM_SRA.md)
and [docs/REPRODUCE_FROM_GENBANK.md](../../docs/REPRODUCE_FROM_GENBANK.md) walk
through the full process.

## One-command prep (recommended)

From `$PROJECT_ROOT` (the directory that contains `code/`):

```bash
# full pipeline (run analysis-2026)
code/run_presets/prepare_run.sh workspace analysis-2026

# phylogeny only (run phylogenetic-analysis-2026, using the same preset data)
code/run_presets/prepare_run.sh workspace phylogenetic-analysis-2026 analysis-2026
```

`prepare_run.sh <workspace> [run_id] [preset_set]` initializes the workspace,
creates the run with the correct set IDs, and installs all the preset files below.
`preset_set` defaults to `run_id`; pass it explicitly when the run name differs from
this preset directory (as the phylogeny-only run does).

To only (re)install the preset files into an already-initialized workspace, use the
same argument convention:

```bash
code/run_presets/install_presets.sh workspace analysis-2026
```

The data downloads are also scripted, so you never copy or fetch files by hand:

- `code/run_presets/fetch_sra_reads.sh workspace <run_id>` — full pipeline:
  download + stage the reads.
- `code/run_presets/fetch_genbank_assemblies.sh workspace <run_id>` — phylogeny:
  download the published assemblies into `genbank_inputs/`.

## Files and destinations

`install_presets.sh` copies every file below into place (`<run>` is the run id);
this table is for reference. Paths are relative to `$PROJECT_ROOT`.

| File | Installed to | Used by |
|------|--------------|---------|
| `samples.tsv` | `workspace/shared/input_sets/hev_c1_current_inputs/metadata/samples.tsv` | full pipeline |
| `reference_accessions.tsv` | `workspace/shared/refdata_sets/hev_c1_default_refs_v1/metadata/reference_accessions.tsv` | both runs |
| `tree_ref_accessions.tsv` | `workspace/shared/refdata_sets/hev_c1_default_refs_v1/metadata/tree_ref_accessions.tsv` | both runs |
| `user.config` | `workspace/runs/<run>/config/user.config` | both runs |
| `sra_accessions.tsv` | `workspace/runs/<run>/sra_accessions.tsv` | full pipeline |
| `genbank_accessions.tsv` | `workspace/runs/<run>/genbank_accessions.tsv` | phylogeny |
| `candidates.tsv` | `workspace/runs/<run>/genbank_inputs/candidates.tsv` | phylogeny |

## Notes

- **`user.config`** sets `taxonomy_assembly_classifier = 'none'`, so the full
  pipeline needs **no Kraken2/Centrifuge database**: the HEV genome is recovered
  from the assembled contigs by BLASTn against the HEV panel plus the minimap2 host
  screen. Set the classifier to `kraken2` (and point `taxonomy_assembly_kraken_db`
  at a standard DB) only if you also want the residual bacteria/archaea/other-virus
  taxonomy breakdown in the contig-taxonomy QC summary.
- **`sra_accessions.tsv`** maps each sample to its SRA run accession; the
  `fetch_sra_reads.sh` helper reads it to download and stage the reads.
- **`genbank_accessions.tsv`** maps the 13 samples that have a deposited assembly to
  GenBank `PZ527877`–`PZ527889` (in sample order). HAR0472 is excluded because it
  did not yield a final assembly.
- **`candidates.tsv`** points at `genbank_inputs/<sample>.fasta` for the same 13
  samples, with passing sentinel depth/coverage values (depth and coverage are not
  meaningful for a finished GenBank genome).
- The reads/assemblies themselves are **not** in this directory: they are
  downloaded from SRA (full pipeline) or GenBank (phylogeny-only), as described in
  the reproduction guides.
