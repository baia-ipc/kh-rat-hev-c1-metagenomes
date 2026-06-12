<p>Each consensus is annotated by three complementary methods that all use the
HEV-C1 reference NC_038504.1 (<em>Hepatitis E virus rat/R63/DEU/2009</em>). Prokka
1.14.6 (kingdom Viruses, genus <em>Rocahepevirus</em>, minimum contig length
200&nbsp;bp) calls CDS de-novo and inherits reference labels via
<code>--proteins</code>; this captures Prodigal-callable ORFs but cannot emit
features that fully overlap other CDS. To recover nested HEV-C1 ORFs
(<code>gp2</code>, <code>gp3</code>, <code>gp6</code>) and to report on
features that are only partially conserved, the reference annotation is
additionally transferred onto each consensus with Liftoff 1.6.3 (minimap2 +
syntenic chaining; thresholds: feature coverage &ge; 0.50, sequence identity
&ge; 0.50). As a sensitivity backup, each reference protein is queried with
tBLASTn (E&nbsp;value &le; 1e-10) against the consensus contigs; subject
coverage is computed by merging HSP intervals.</p>

<p>Per-consensus collinearity with the reference is assessed by aligning the
reference FASTA to the consensus with minimap2 <code>-x asm20 --cs</code>,
filtering alignment blocks below 0.85 identity, and projecting each reference
feature's coordinates onto consensus space. A per-sample structural status is
emitted from this projection: <em>collinear</em>, <em>gap_only</em>,
<em>multi_contig</em>, <em>inversion</em>, <em>translocation</em>,
<em>rearranged</em>, or <em>incomplete</em>. A per-sample reference-vs-consensus
dotplot is rendered with nucmer/mummerplot for visual confirmation.</p>

<p>The coordinate-aware presence matrix is the headline result: per (sample,
gene) the call is <code>F</code> when Liftoff transfers the feature at full
thresholds (suffix <code>*t</code> when only tBLASTn supports the call),
<code>P</code> for partial transfers, and <code>-</code> when nothing meets the
partial threshold. The Prokka de-novo matrix is retained as a supplementary
section for traceability.</p>

<p>Each consensus is then prepared for GenBank submission. CDS reading frames
are restored with MACSE 2.07, which codon-aware aligns each canonical gene
(ORF1/ORF2/ORF3) against the reference CDS and flags frameshift indels; the
frame is repaired by inserting an N (an explicit ambiguity) at every flagged
position, leaving genes that already translate cleanly untouched. The corrected
consensus is re-projected with miniprot 0.18 to write a submission GFF in which
each CDS carries its reading frame as <code>codon_start</code> and is marked
5'/3'-partial only when its missing terminal residues cannot fit before the
contig edge; such partial CDS are annotated from the contig boundary. Canonical
genes are always retained; accessory ORFs (ORF4/ORF5/ORF6) are kept only when
complete (Met start, no internal stops) and similar to the reference at the
amino-acid level, and any CDS that would still translate with an internal stop
is withheld for manual review. The curated GFF is converted to an NCBI 5-column
feature table.</p>

<p><strong>References:</strong></p>

<p>Seemann T. Prokka: rapid prokaryotic genome annotation. <em>Bioinformatics</em>. 2014;30(14):2068-2069. https://doi.org/10.1093/bioinformatics/btu153</p>

<p>Shumate A, Salzberg SL. Liftoff: accurate mapping of gene annotations. <em>Bioinformatics</em>. 2021;37(12):1639-1643. https://doi.org/10.1093/bioinformatics/btaa1016</p>

<p>Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications. <em>BMC Bioinformatics</em>. 2009;10:421. https://doi.org/10.1186/1471-2105-10-421</p>

<p>Li H. Minimap2: pairwise alignment for nucleotide sequences. <em>Bioinformatics</em>. 2018;34(18):3094-3100. https://doi.org/10.1093/bioinformatics/bty191</p>

<p>Li H. Protein-to-genome alignment with miniprot. <em>Bioinformatics</em>. 2023;39(1):btad014. https://doi.org/10.1093/bioinformatics/btad014</p>

<p>Ranwez V, Douzery EJP, Cambon C, Chantret N, Delsuc F. MACSE v2: toolkit for the alignment of coding sequences accounting for frameshifts and stop codons. <em>Mol Biol Evol</em>. 2018;35(10):2582-2584. https://doi.org/10.1093/molbev/msy159</p>

<p>Marçais G, Delcher AL, Phillippy AM, et al. MUMmer4: A fast and versatile genome alignment system. <em>PLoS Comput Biol</em>. 2018;14(1):e1005944. https://doi.org/10.1371/journal.pcbi.1005944</p>

<p>Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. <em>Bioinformatics</em>. 2009;25(11):1422-1423. https://doi.org/10.1093/bioinformatics/btp163</p>
