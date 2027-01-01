process SORT {
    container "quay.io/biocontainers/samtools:1.22.1--h96c455f_0"
    conda "${projectDir}/envs/samtools.yml"
    publishDir params.out, mode: 'copy', overwrite: true

    input:
    path sam
    path fasta

    output:
    tuple path('NA12878.bam'), path('NA12878.bam.bai'), emit: aligned
    path 'NA12878.stats.txt', emit: stats
    path 'NA12878.flagstat.txt', emit: flags
    path 'reference.fa.fai', emit: fai

    script:
    """
    samtools faidx $fasta
    samtools sort -o NA12878.bam $sam
    samtools index NA12878.bam
    samtools stats NA12878.bam > NA12878.stats.txt
    samtools flagstat NA12878.bam > NA12878.flagstat.txt
    """
}
