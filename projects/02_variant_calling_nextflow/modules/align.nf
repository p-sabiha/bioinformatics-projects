process ALIGN {
    container "quay.io/biocontainers/bwa:0.7.19--h577a1d6_1"
    conda "${projectDir}/envs/bwa.yml"

    input:
    tuple path(r1), path(r2)
    path index

    output:
    path 'NA12878.sam'

    script:
    """
    bwa mem -R '@RG\\tID:subset\\tSM:NA12878\\tPL:ILLUMINA' genome.fa $r1 $r2 > NA12878.sam
    """
}
