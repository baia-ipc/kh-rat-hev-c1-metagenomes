<p>Quality-trimmed paired-end reads were mapped first to the
<em>Rattus norvegicus</em> host reference and then to the <em>Homo sapiens</em>
reference with BWA-MEM. After each mapping stage, only read pairs for which
both mates remained unmapped were retained, using SAMtools to process the
alignment records and recover the surviving non-host FASTQ pairs. Per-sample
read accounting after rat and human depletion was summarized and rendered in a
MultiQC report (Danecek et al., 2021; Ewels et al., 2016; Li and Durbin,
2009).</p>

<p><strong>References:</strong></p>

<p>Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and
BCFtools. <em>GigaScience</em>. 2021;10(2):giab008.
doi:10.1093/gigascience/giab008.</p>

<p>Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis
results for multiple tools and samples in a single report.
<em>Bioinformatics</em>. 2016;32(19):3047-3048.
doi:10.1093/bioinformatics/btw354.</p>

<p>Li H, Durbin R. Fast and accurate short read alignment with Burrows-Wheeler
transform. <em>Bioinformatics</em>. 2009;25(14):1754-1760.
doi:10.1093/bioinformatics/btp324.</p>
