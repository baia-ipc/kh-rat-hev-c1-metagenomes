<p>Human-depleted read pairs were taxonomically classified with a configurable backend, with Kraken2 used as the default implementation and Centrifuge supported as an alternative backend. Read pairs retained for assembly were extracted from the classifier output by selecting reads assigned within the configured HEV-family root taxon when the database exposed taxonomy metadata, or otherwise by retaining classified pairs as a fallback. The retained read pairs were assembled with both MEGAHIT and metaSPAdes. All contigs from both assemblies were screened against the project HEV-C1 reference panel with BLASTn, and supported contigs were ordered and oriented into a sample-specific draft reference. The quality-trimmed read pairs were then remapped to each draft with BWA-MEM and the draft was polished with Pilon to correct residual base and indel assembly errors, including the frame-disrupting indels at the contig tips. The reads were re-mapped to the polished sequence with BWA-MEM, processed with SAMtools, and positions below 5x depth were N-masked with BEDTools to produce a full-length consensus without low-confidence ends. Candidate assemblies were compared per sample, and the selected draft was summarized together with extracted-read counts, depth, and horizontal coverage in this report.</p>

<p><strong>References:</strong></p>

<p>Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. BLAST+: architecture and applications. <em>BMC Bioinformatics</em>. 2009;10:421. https://doi.org/10.1186/1471-2105-10-421</p>

<p>Kim D, Song L, Breitwieser FP, Salzberg SL. Centrifuge: rapid and sensitive classification of metagenomic sequences. <em>Genome Research</em>. 2016;26(12):1721-1729. https://doi.org/10.1101/gr.210641.116</p>

<p>Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. <em>GigaScience</em>. 2021;10(2):giab008. https://doi.org/10.1093/gigascience/giab008</p>

<p>Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv. 2013:1303.3997. https://arxiv.org/abs/1303.3997</p>

<p>Walker BJ, Abeel T, Shea T, et al. Pilon: an integrated tool for comprehensive microbial variant detection and genome assembly improvement. <em>PLoS ONE</em>. 2014;9(11):e112963. https://doi.org/10.1371/journal.pone.0112963</p>

<p>Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. <em>Bioinformatics</em>. 2010;26(6):841-842. https://doi.org/10.1093/bioinformatics/btq033</p>

<p>Li D, Liu CM, Luo R, Sadakane K, Lam TW. MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. <em>Bioinformatics</em>. 2015;31(10):1674-1676. https://doi.org/10.1093/bioinformatics/btv033</p>

<p>Nurk S, Meleshko D, Korobeynikov A, Pevzner PA. metaSPAdes: a new versatile metagenomic assembler. <em>Genome Research</em>. 2017;27(5):824-834. https://doi.org/10.1101/gr.213959.116</p>

<p>Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. <em>Genome Biology</em>. 2019;20:257. https://doi.org/10.1186/s13059-019-1891-0</p>
