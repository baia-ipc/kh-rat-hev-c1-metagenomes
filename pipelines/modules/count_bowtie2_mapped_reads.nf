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
    # Count total host-depleted reads
    total_depleted_reads=\$(zcat ${depleted_read1.inspect()} | wc -l)
    total_depleted_reads=\$((total_depleted_reads / 4))

    # Get consensus genome length
    consensus_length=\$(seqkit stats ${consensus_fasta.inspect()} | tail -1 | awk '{print \$5}' | tr -d ',')

    # Count mapped reads (SAM flag 4 = unmapped, so -F 4 = mapped)
    consensus_reads=\$(samtools view -c -F 4 ${consensus_bam.inspect()})
    reference_reads=\$(samtools view -c -F 4 ${reference_bam.inspect()})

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

    # Write header and data
    cat > mapping_comparison_${sample_id}.tsv <<EOF
Sample_ID\tHost-Depleted_Reads\tConsensus_Genome_Length_bp\tReads_Mapped_to_Consensus\t%_Reads_Mapped_to_Consensus\tReads_Mapped_to_Reference\t%_Reads_Mapped_to_Reference\tReference_Genome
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
    # Write header
    echo -e "Sample_ID\\tReads_Consensus\\tReads_Reference\\t%_Consensus\\t%_Reference" > mapping_comparison.tsv

    # Append data from each file, skipping headers
    for f in ${comparison_tsvs}; do
      tail -n +2 \$f >> mapping_comparison.tsv
    done
    """
}
