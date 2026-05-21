<p>Per-consensus annotation was generated with Prokka 1.14.6 in viral mode, providing the annotated HEV-C1 reference genome (NC_038504.1, <em>Hepatitis E virus rat/R63/DEU/2009</em>) as a trusted protein set via <code>--proteins</code>. Reference proteins were extracted from the GenBank record with BioPython; their FASTA headers encode the reference gene name (first token) and product (remainder), so Prokka transfers HEV-C1 gene labels onto matching CDS in each consensus. Prokka was run with kingdom <code>Viruses</code>, genus <code>Rocahepevirus</code>, and a minimum contig length of 200&nbsp;bp.</p>

<p>Reference-feature coverage was scored by gene-name match between Prokka GFF entries (attributes <code>gene</code>, <code>Name</code>, <code>product</code>, in that order) and the GenBank CDS table of the reference. The per-consensus presence matrix marks <code>X</code> when at least one Prokka CDS for that sample shares a normalised gene-name label with a reference feature. The per-sample summary counts annotated contigs, total CDS, matched and missing reference features, and any extra CDS whose labels do not match the reference.</p>

<p><strong>References:</strong></p>

<p>Seemann T. Prokka: rapid prokaryotic genome annotation. <em>Bioinformatics</em>. 2014;30(14):2068-2069. https://doi.org/10.1093/bioinformatics/btu153</p>

<p>Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. <em>Bioinformatics</em>. 2009;25(11):1422-1423. https://doi.org/10.1093/bioinformatics/btp163</p>
