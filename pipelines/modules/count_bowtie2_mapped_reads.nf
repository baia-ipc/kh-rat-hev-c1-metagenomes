/*
 * Count mapped reads from bowtie2 BAM files and generate comparison table.
 *
 * Method:
 * - counts mapped reads in each BAM file using samtools
 * - generates summary TSV with read counts and percentages
 *
 * Usage:
 *   Import `COUNT_BOWTIE2_MAPPED_READS` after mapping is complete
 *   to summarize and compare read counts.
 *
 */
process COUNT_BOWTIE2_MAPPED_READS {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
    publishDir "${launchDir}/${params.taxonomy_assembly_bowtie2_comparison_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(consensus_bam), path(reference_bam)

    output:
    path("mapping_comparison_${sample_id}.tsv"), emit: comparison_tsv

    script:
    """
    # Count mapped reads (SAM flag 4 = unmapped, so -F 4 = mapped)
    consensus_reads=\$(samtools view -c -F 4 ${consensus_bam.inspect()})
    reference_reads=\$(samtools view -c -F 4 ${reference_bam.inspect()})

    # Calculate totals
    total_reads=\$((consensus_reads + reference_reads))

    # Calculate percentages
    if [ \$total_reads -gt 0 ]; then
      consensus_pct=\$(echo "scale=1; (\$consensus_reads / \$total_reads) * 100" | bc)
      reference_pct=\$(echo "scale=1; (\$reference_reads / \$total_reads) * 100" | bc)
    else
      consensus_pct=0.0
      reference_pct=0.0
    fi

    # Write header and data
    cat > mapping_comparison_${sample_id}.tsv <<EOF
Sample_ID\tReads_Consensus\tReads_Reference\t%_Consensus\t%_Reference
${sample_id}\t\$consensus_reads\t\$reference_reads\t\$consensus_pct%\t\$reference_pct%
EOF
    """
}

process MERGE_READ_COUNTS {
    label 'taxonomy_assembly_tool'
    conda "${projectDir}/../${params.taxonomy_assembly_env}"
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
