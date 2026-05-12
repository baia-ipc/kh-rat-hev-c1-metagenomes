# Phylogenetic Analysis Methods

## Overview
Phylogenetic trees were constructed from high-quality consensus sequences and reference sequences representing HEV genotypes C1, C2, C3, and C4 to infer evolutionary relationships and assess sequence diversity.

## Consensus Selection
Consensus sequences were filtered based on quality metrics derived from read mapping to draft references:
- Minimum mean depth: 50x
- Maximum N content: 5%
- Minimum reference coverage breadth: 90%

These filters ensure that only high-confidence consensus sequences are included in the alignment and tree inference.

## Sequence Alignment
Multiple sequence alignment was performed using MAFFT (v7.481+) with the L-INS-i algorithm. This algorithm employs local pair alignment with iterative refinement and is particularly suitable for aligning divergent sequences such as different HEV genotypes.

Command: `mafft --localpair --maxiterate 1000 --thread [n] input.fasta`

## Alignment Trimming
The aligned sequences were trimmed using trimAl (v1.4.1+) with automated parameter selection. The automated1 mode removes poorly aligned columns and regions with high sequence divergence, improving phylogenetic signal.

Command: `trimal -in alignment.fasta -out trimmed.fasta -automated1`

## Phylogenetic Tree Inference
Phylogenetic trees were inferred using IQ-TREE (v2.2.0+) with the following settings:
- **Model selection**: Automatic model selection using Modelfinder (MFP) to find the best-fit nucleotide substitution model based on BIC
- **Tree search**: IQ-TREE maximum likelihood tree search
- **Branch support**: 1000 ultrafast bootstrap replicates (-bb 1000)
- **Alternative test**: 1000 SH-aLRT test replicates (-alrt 1000)
- **Multicore**: Automatic thread allocation (-T AUTO)

Command: `iqtree2 -s trimmed.fasta -m MFP -bb 1000 -alrt 1000 -T AUTO`

## Output Files
- **tree.treefile**: Consensus tree in Newick format with branch support values
- **tree.nexus**: Tree in Nexus format for further analysis in phylogenetic software
- **tree.contree**: Consensus tree from bootstrap analysis
- **tree.iqtree**: Full model selection and tree inference details
- **mafft_aligned.fasta**: Multiple sequence alignment
- **trimmed_aligned.fasta**: Trimmed alignment used for tree inference

## References
- Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Mol Biol Evol. 2013;30(4):772-780.
- Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T. trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics. 2009;25(15):1972-1973.
- Minh BQ, Schmidt HA, Chernomor O, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Mol Biol Evol. 2020;37(5):1530-1534.
