/*
 * Count mapped reads from bowtie2 BAM files and generate comparison table.
 *
 * Method:
 * - counts mapped reads in each BAM file using samtools
 * - counts total host-depleted reads from input FASTQ
 * - gets consensus genome length from consensus FASTA
 * - generates summary TSV with comprehensive mapping statistics
 *
 * Usage:
 *   Import `COUNT_BOWTIE2_MAPPED_READS` after mapping is complete
 *   to summarize and compare read counts with genome lengths.
 *
 */
process COUNT_BOWTIE2_MAPPED_READS {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_comparison_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(assembler), path(consensus_fasta), path(consensus_bam), path(reference_bam), path(depleted_read1), path(depleted_read2)

    output:
    path("mapping_comparison_${sample_id}.tsv"), emit: comparison_tsv

    script:
    """
    # Count total host-depleted reads from FASTQ (read1 paired-end)
    # Each read = 4 lines in FASTQ, so total reads = lines/4
    total_depleted_reads=\$(zcat ${depleted_read1.inspect()} | wc -l)
    total_depleted_reads=\$((total_depleted_reads / 4))

    # Get consensus genome length: count actual nucleotides in FASTA
    # Remove header lines and concatenate sequence, then count length
    consensus_length=\$(grep -v "^>" ${consensus_fasta.inspect()} | tr -d '\\n' | wc -c)

    # Count mapped READ PAIRS using samtools (not individual reads)
    # Use -f 1 to only count properly paired reads (in a pair), then divide by 2
    # This correctly counts read pairs, not individual alignments
    consensus_reads=\$(samtools view -c -F 4 -f 1 ${consensus_bam.inspect()})
    consensus_reads=\$((consensus_reads / 2))
    reference_reads=\$(samtools view -c -F 4 -f 1 ${reference_bam.inspect()})
    reference_reads=\$((reference_reads / 2))

    # Calculate percentages with proper precision
    if [ \$total_depleted_reads -gt 0 ]; then
      consensus_pct=\$(awk -v r=\$consensus_reads -v t=\$total_depleted_reads 'BEGIN {printf "%.2f", (r / t) * 100}')
      reference_pct=\$(awk -v r=\$reference_reads -v t=\$total_depleted_reads 'BEGIN {printf "%.2f", (r / t) * 100}')
    else
      consensus_pct="0.00"
      reference_pct="0.00"
    fi

    # Reference genome accession only
    reference_genome="NC_038504.1"

    # Write data only (no header - will be added during merge)
    cat > mapping_comparison_${sample_id}.tsv <<EOF
${sample_id}\t\$total_depleted_reads\t\$consensus_length\t\$consensus_reads\t\$consensus_pct\t\$reference_reads\t\$reference_pct\t\$reference_genome
EOF
    """
}

process MERGE_READ_COUNTS {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../pipelines/conda_env/bowtie2_mapping.yml"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_comparison_dir}", mode: 'copy', overwrite: true

    input:
    path(comparison_tsvs)

    output:
    path("mapping_comparison.tsv"), emit: merged_tsv

    script:
    """
    # Write header with formatted column names
    echo -e "Sample ID\\tHost-depleted Reads\\tConsensus Genome Length(bp)\\tReads Mapped to Consensus\\tReads Mapped to Consensus(%)\\tReads Mapped to Reference\\tReads Mapped to Reference(%)\\tReference Genome" > mapping_comparison.tsv

    # Append data from each file (no headers to skip)
    for f in ${comparison_tsvs}; do
      cat \$f >> mapping_comparison.tsv
    done
    """
}
