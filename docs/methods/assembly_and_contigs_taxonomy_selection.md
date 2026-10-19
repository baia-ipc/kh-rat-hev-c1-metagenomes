<p>Human-depleted read pairs were assembled directly with metaSPAdes, without a read-classification filter before assembly. Assembly contigs were screened against rat, human, and HEV references with minimap2, and host-mapping contigs were excluded before HEV-supported contigs were ordered and oriented into a sample-specific draft reference. The selected taxonomy backend was then used to label the remaining non-host contigs for broad reporting of other detected viruses and non-viral background. The quality-trimmed read pairs were remapped to each draft with BWA-MEM, processed with SAMtools and BCFtools, and converted into a consensus sequence masked below 5x depth. Candidate assemblies were summarized together with contig-support provenance, depth, and horizontal coverage in this report.</p>

<p><strong>References:</strong></p>

<p>Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. <em>GigaScience</em>. 2021;10(2):giab008. https://doi.org/10.1093/gigascience/giab008</p>

<p>Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv. 2013:1303.3997. https://arxiv.org/abs/1303.3997</p>

<p>Li H. Minimap2: pairwise alignment for nucleotide sequences. <em>Bioinformatics</em>. 2018;34(18):3094-3100. https://doi.org/10.1093/bioinformatics/bty191</p>

<p>Nurk S, Meleshko D, Korobeynikov A, Pevzner PA. metaSPAdes: a new versatile metagenomic assembler. <em>Genome Research</em>. 2017;27(5):824-834. https://doi.org/10.1101/gr.213959.116</p>

<p>Kim D, Song L, Breitwieser FP, Salzberg SL. Centrifuge: rapid and sensitive classification of metagenomic sequences. <em>Genome Research</em>. 2016;26(12):1721-1729. https://doi.org/10.1101/gr.210641.116</p>

<p>Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. <em>Genome Biology</em>. 2019;20:257. https://doi.org/10.1186/s13059-019-1891-0</p>
