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
    # Count total host-depleted reads (paired-end = 2 reads per fragment, so divide by 2)
    total_depleted_reads=\$(zcat ${depleted_read1.inspect()} | wc -l)
    total_depleted_reads=\$((total_depleted_reads / 4))

    # Get consensus genome length (use column 2 which is sequence length)
    consensus_length=\$(seqkit stats -T ${consensus_fasta.inspect()} | tail -1 | awk '{print \$2}')

    # Count properly paired mapped reads (SAM flag -f 2 = properly paired, -F 4 = not unmapped)
    consensus_reads=\$(samtools view -c -f 2 ${consensus_bam.inspect()})
    reference_reads=\$(samtools view -c -f 2 ${reference_bam.inspect()})

    # Divide by 2 since each properly paired fragment has 2 reads in BAM
    consensus_reads=\$((consensus_reads / 2))
    reference_reads=\$((reference_reads / 2))

    # Calculate percentages based on total depleted reads
    if [ \$total_depleted_reads -gt 0 ]; then
      consensus_pct=\$(echo "scale=2; (\$consensus_reads / \$total_depleted_reads) * 100" | bc)
      reference_pct=\$(echo "scale=2; (\$reference_reads / \$total_depleted_reads) * 100" | bc)
    else
      consensus_pct=0.0
      reference_pct=0.0
    fi

    # Reference genome info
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
    # Write header once
    echo -e "Sample_ID\\tHost-Depleted_Reads\\tConsensus_Genome_Length_bp\\tReads_Mapped_to_Consensus\\t%_Reads_Mapped_to_Consensus\\tReads_Mapped_to_Reference\\t%_Reads_Mapped_to_Reference\\tReference_Genome" > mapping_comparison.tsv

    # Append data from each file (no headers to skip)
    for f in ${comparison_tsvs}; do
      cat \$f >> mapping_comparison.tsv
    done
    """
}
