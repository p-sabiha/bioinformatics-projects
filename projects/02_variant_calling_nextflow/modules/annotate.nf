process ANNOTATE {
    container "quay.io/biocontainers/snpeff:5.2--hdfd78af_3"
    conda "${projectDir}/envs/snpeff.yml"
    publishDir params.out, mode: 'copy', overwrite: true

    input:
    path vcf
    path fasta
    path gtf

    output:
    path 'annotated.vcf'

    script:
    """
    mkdir -p db/local22
    cp $fasta db/local22/sequences.fa
    cp $gtf db/local22/genes.gtf
    printf 'data.dir = ./db/\\nlocal22.genome : Human_GRCh38_chr22\\n' > local.config
    snpEff build -c local.config -nodownload -gtf22 -noCheckCds -noCheckProtein local22
    snpEff ann -c local.config -nodownload -noStats local22 $vcf > annotated.vcf
    grep -q '^##INFO=<ID=ANN,' annotated.vcf
    """
}
