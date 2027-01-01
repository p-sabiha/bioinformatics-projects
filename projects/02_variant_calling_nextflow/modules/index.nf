process INDEX {
    container "quay.io/biocontainers/bwa:0.7.19--h577a1d6_1"
    conda "${projectDir}/envs/bwa.yml"

    input:
    path fasta

    output:
    path 'genome.fa*'

    script:
    """
    cp $fasta genome.fa
    bwa index genome.fa
    """
}
