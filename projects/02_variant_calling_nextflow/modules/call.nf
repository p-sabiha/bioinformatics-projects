process CALL {
    container "quay.io/biocontainers/bcftools:1.22--h3a4d415_1"
    conda "${projectDir}/envs/bcftools.yml"
    publishDir params.out, mode: 'copy', overwrite: true

    input:
    tuple path(bam), path(bai)
    path fasta
    path fai
    path comparison

    output:
    path 'candidates.vcf', emit: raw
    path 'filtered.vcf', emit: passing
    path 'giab.vcf', emit: benchmark

    script:
    """
    bcftools mpileup -Ou -q 20 -Q 20 -a FORMAT/DP,FORMAT/AD -f $fasta $bam \
        | bcftools call -mv -Ou | bcftools norm -m -any -f $fasta -Ov -o candidates.vcf
    bcftools view -i 'QUAL>=30 && FMT/DP>=10 && ALT!="*"' -Ov -o filtered.vcf candidates.vcf
    bcftools norm -m -any -f $fasta $comparison -Ou \
        | bcftools view -f PASS -v snps,indels -e 'ALT="*"' -Ov -o giab.vcf
    """
}
