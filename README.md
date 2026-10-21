# HEV-C1 analysis pipeline

The pipeline takes paired-end Illumina metagenomic reads from HEV-C1–positive
*Rattus norvegicus* liver samples (Cambodia, Guillebaud et al. 2025) and runs the
full workflow:

1. reference-data preparation (viral + host genomes),
2. tree reference-data preparation (phylogenetic reference panel),
3. read QC and trimming (FastQC + fastp),
4. host depletion against the rat genome and then the human genome,
5. assembly + contig taxonomy selection + draft reference + remap + consensus,
6. polishing and annotation (frame restoration, ORF annotation, submission bundle),
7. phylogenetic analysis (MAFFT alignment + maximum-likelihood tree),
8. pairwise nucleotide identity among the HEV-C1 genomes,
9. gene trees for ORF1, ORF2 and ORF3,
10. variant analysis (ORF-level substitutions and indels against the HEV-C1 reference).

Everything the pipeline computes is written into a self-contained `workspace/`
tree.

## Reproducing the published results

There are two ways to reproduce the published results:

- **From SRA — full pipeline** (run `analysis-2026`). Start from the raw sequencing
  reads (SRA BioProject `PRJNA1478408`) and run the entire pipeline, regenerating
  the polished genome assemblies and the phylogenetic analyses.
  → [docs/REPRODUCE_FROM_SRA.md](docs/REPRODUCE_FROM_SRA.md)

- **From GenBank — phylogeny only** (run `phylogenetic-analysis-2026`). Start from
  the published genome assemblies (GenBank `PZ527877`–`PZ527889`) and run
  only the phylogenetic analysis.
  → [docs/REPRODUCE_FROM_GENBANK.md](docs/REPRODUCE_FROM_GENBANK.md)

---

## Further documentation

- [docs/PIPELINE_MANUAL.md](docs/PIPELINE_MANUAL.md) — complete pipeline reference
  (workspace model, wrappers, parameters, outputs).