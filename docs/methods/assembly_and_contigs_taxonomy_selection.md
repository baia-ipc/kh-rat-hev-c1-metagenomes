<p>Human-depleted read pairs were assembled directly with metaSPAdes, without a read-classification filter before assembly. Assembly contigs were screened against rat, human, and HEV references with minimap2, and host-mapping contigs were excluded before HEV-supported contigs were ordered and oriented into a sample-specific draft reference. The selected taxonomy backend was then used to label the remaining non-host contigs for broad reporting of other detected viruses and non-viral background. The quality-trimmed read pairs were remapped to each draft with BWA-MEM and the draft was polished with Pilon to correct residual base and indel assembly errors, including the frame-disrupting indels at the contig tips. The reads were then re-mapped to the polished sequence with BWA-MEM, processed with SAMtools, and positions below 5x depth were N-masked with BEDTools to produce a full-length consensus without low-confidence ends. Candidate assemblies were summarized together with contig-support provenance, depth, and horizontal coverage in this report.</p>

<p><strong>References:</strong></p>

<p>Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. <em>GigaScience</em>. 2021;10(2):giab008. https://doi.org/10.1093/gigascience/giab008</p>

<p>Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv. 2013:1303.3997. https://arxiv.org/abs/1303.3997</p>

<p>Walker BJ, Abeel T, Shea T, et al. Pilon: an integrated tool for comprehensive microbial variant detection and genome assembly improvement. <em>PLoS ONE</em>. 2014;9(11):e112963. https://doi.org/10.1371/journal.pone.0112963</p>

<p>Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. <em>Bioinformatics</em>. 2010;26(6):841-842. https://doi.org/10.1093/bioinformatics/btq033</p>

<p>Li H. Minimap2: pairwise alignment for nucleotide sequences. <em>Bioinformatics</em>. 2018;34(18):3094-3100. https://doi.org/10.1093/bioinformatics/bty191</p>

<p>Nurk S, Meleshko D, Korobeynikov A, Pevzner PA. metaSPAdes: a new versatile metagenomic assembler. <em>Genome Research</em>. 2017;27(5):824-834. https://doi.org/10.1101/gr.213959.116</p>

<p>Kim D, Song L, Breitwieser FP, Salzberg SL. Centrifuge: rapid and sensitive classification of metagenomic sequences. <em>Genome Research</em>. 2016;26(12):1721-1729. https://doi.org/10.1101/gr.210641.116</p>

<p>Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. <em>Genome Biology</em>. 2019;20:257. https://doi.org/10.1186/s13059-019-1891-0</p>
