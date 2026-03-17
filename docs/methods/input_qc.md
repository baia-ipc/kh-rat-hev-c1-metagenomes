<p>Paired-end input FASTQ files were validated against the curated sample
manifest before quality control and preprocessing. Raw-read quality summaries
were generated with FastQC and aggregated with MultiQC. Adapter and quality
filtering were then performed with fastp using paired-end adapter detection, a
minimum read length of 50 bases, and a quality threshold of Q20, followed by a
second FastQC/MultiQC pass on the filtered reads. Sample-level read retention
before and after filtering was summarized from the fastp JSON metrics (Chen et
al., 2018; Ewels et al., 2016).</p>

<p><strong>References:</strong></p>

<p>Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ
preprocessor. <em>Bioinformatics</em>. 2018;34(17):i884-i890.
doi:10.1093/bioinformatics/bty560.</p>

<p>Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis
results for multiple tools and samples in a single report.
<em>Bioinformatics</em>. 2016;32(19):3047-3048.
doi:10.1093/bioinformatics/btw354.</p>
