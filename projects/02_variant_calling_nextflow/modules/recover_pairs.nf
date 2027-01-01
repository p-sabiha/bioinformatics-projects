process RECOVER_PAIRS {
    container "quay.io/biocontainers/samtools:1.22.1--h96c455f_0"
    conda "${projectDir}/envs/samtools.yml"

    input:
    path bam

    output:
    tuple path('NA12878_R1.fastq.gz'), path('NA12878_R2.fastq.gz')

    script:
    """
    samtools quickcheck -v $bam
    samtools collate -u -O $bam | samtools fastq -n -F 0xF00 \
        -1 NA12878_R1.fastq.gz -2 NA12878_R2.fastq.gz -0 /dev/null -s /dev/null -
    """
}
