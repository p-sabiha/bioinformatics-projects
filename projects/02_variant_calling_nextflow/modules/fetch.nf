process FETCH {
    // The host's analysis environment provides Python and the shared download helper.
    input:
    path helper

    output:
    path 'NA12878.bam', emit: bam
    path 'reference.fa', emit: reference
    path 'chr22.gtf', emit: gtf
    path 'truth.vcf.gz', emit: comparison

    script:
    """
    python "$helper" --stage
    """
}
