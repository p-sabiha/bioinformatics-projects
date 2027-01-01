process TRIM {
    container "quay.io/biocontainers/fastp:0.24.3--heae3180_0"
    conda "${projectDir}/envs/fastp.yml"

    input:
    tuple path(r1), path(r2)

    output:
    tuple path('R1.trim.fq.gz'), path('R2.trim.fq.gz'), emit: reads
    path 'NA12878.fastp.json', emit: report

    script:
    """
    fastp -w 2 -i $r1 -I $r2 -o R1.trim.fq.gz -O R2.trim.fq.gz \
        --detect_adapter_for_pe --length_required 50 --json NA12878.fastp.json
    """
}
